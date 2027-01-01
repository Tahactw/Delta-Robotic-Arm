"""Static parity contract (#9254): scripts/analyze_results.py identifier-icositetradary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_icositetradary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_icositetradary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_ICOSITETRADARY,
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
def cM():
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
def ji(ids):
 return Counter(ids)
def gX(ids,target):
 return sorted(x for x,f in ji(ids).items()if f==target)
def n1(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sn(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sB(vals):
 if not vals:
  return 0.0
 mu=sn(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sn(vals)),r12(n1(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def do(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rP(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def rg(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def ss(freqs,n=None,v=None,js=None,nN=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nN is None:
  nN=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nN):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rP(big_a+1)-sum(((f+a)/big_a)*rP(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sj=rows[0]if rows else None
 for r in rows:
  if sj is None or r["w"]>sj["w"]:
   sj=r
 return{"rows":rows,"primary":primary,"map":sj,"n":n,"v":v}
ic=0.5772156649015328606
def df(k):
 pZ=sum(1/j for j in range(1,k));psi_k= -ic+pZ
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 p5=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*p5
def di(freq):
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
def dV(ids):
 freq=ji(ids);n,v=len(ids),len(freq)
 kY=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jI=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kY],[(label,0.0)for label in
   jI],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=do(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sy=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+df(f))for f in freq.
  values())
 pD=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pD*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qh=0.0
  for ident,f in freq.items():
   sJ=dict(freq);sJ[ident]-=1;qh+=(f/n)*do(sJ)
  nE=n*h-(n-1)*qh
 else:
  nE=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 rX=[("miller_madow",h+corr),("panzeri_treves",sy),(
  "grassberger",grassberger),("hausser_strimmer",di(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nE)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sQ=sum(1 for f in freq.values()if f>10)
 rM=sum(1 for f in freq.values()if 2<=f<=10)
 kG=(sQ+rM/theta if theta>0 else float(v))
 if pD>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pD*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pD+v1/pD*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jl=(v/pD if pD>0 else float(v))
 qY=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",kG),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jl),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return rX,qY,sd_b
def ho(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rP(big_a+1)-sum(((f+beta)/big_a)*rP(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gn(freqs,sK):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sK>=1:
  return 0.0
 return-sum((1-sK)*(f/n)*math.log((1-sK)*(f/n))for f in freqs)
def ta(freqs,sK,split):
 base=gn(freqs,sK)
 if sK>0 and split>0:
  return base+sK*math.log(split/sK)
 return base
def mv(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sK=v1/(n+v1)if n+v1>0 else 0.0
 return(gn(freqs,sK),ta(freqs,sK,v1),sK)
def kZ(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def i2(ps,qs):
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
def kn_qs(freqs,pK=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pK*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pK,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def f5(freq):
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
 _,_,_,_,c1,c2,c3=f5(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lB(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kZ(qs),kZ(qms),lam
def hC(freq):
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
def lA(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kZ(jm_qs(freqs)),hC(freq))
def p7(freq,oC=5,pK=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>oC for f in freqs];rN=n if n_q is None else n_q
 qs=[(f-pK)/rN if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sK=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sV=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sK/sV if sV else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kZ(qs),"alpha":alpha,"r":sK,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hB(freq):
 raw=p7(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,oC=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>oC for f in freqs];rN=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rN if s and rN else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kZ(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mb(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def fb(freq,kmax=10,rm=False,use_z=True,jT=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qC=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qC):
  q=qC[idx-1]if idx else 0;t=(qC[idx+1]if idx+1<len(qC)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qC if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jT is not None:
  b=jT;a=sn([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rm else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sn(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oq(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sT(freq,kmax=10,rm=False,use_z=True,jT=None,
 sK=None,pK="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=fb(freq,kmax=kmax,rm=
  rm,use_z=use_z,jT=jT)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sK is None else sK
 def pW(k):
  if pK=="none":
   return float(k)
  if pK=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oq(k,b)
 fstars=[pW(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kZ(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jQ(freq):
 raw=sT(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dl(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hz(tb):
 items=sorted(tb.items())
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
def bU(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def h0(freq):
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
def ea(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hz(freq);h_bits=do(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fF(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mV(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lH(seq):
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
def sf(seq,mt=None):
 parse=lH(seq);v=(len(set(seq))if mt is None else mt)
 literal=mV(max(v,1))
 bits=sum(mV(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mV(max(parse["dict_size"],1))
 return parse,float(bits)
def sg(seq):
 n=len(seq);freq=ji(seq)
 h_bits=(do(freq)/math.log(2)if n else 0.0);parse,bits=sf(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def mh(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jO(seq):
 sent="__sentinel__";sD=set(seq)
 while sent in sD:
  sent+="_"
 return sent
def h7(ranks):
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
def cb(ranks):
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
def lX(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sP(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bV(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pw(seq,gd="first",qw=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=mh)
 if gd=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cb([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jO(seq);ext=seq+[sent]
  if gd=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=h7([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sP(last)
 if qw is not None:
  hM=list(qw)
 elif sent is not None:
  hM=[sent]+alphabet
 else:
  hM=alphabet
 mtf=lX(last,hM)
 h_mtf_bits=bV(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bV(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 m3=[];idx=primary_index
 for _ in range(m):
  m3.append(last[idx]);idx=lf[idx]
 sI=m3[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sI==ext,}
def qM(seq,n0=2,method="C",mq=True,qu=None):
 seq=list(seq);n=len(seq);s6=len(set(seq))
 s7=(s6 if qu is None else qu)
 contexts={o:{}for o in range(n0+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jC=None
  for order in range(n0,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rJ=contexts[order].get(ctx)
   if not rJ:
    escape_counts[order]+=1
    continue
   total=sum(rJ.values());distinct=len(rJ);c=rJ.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jC=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jC is None:
   jC= -1;prob*=(1/s7 if s7>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jC)
  if mq or jC<0:
   top=n0
  else:
   top=jC
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rJ=contexts[order].setdefault(ctx,Counter());rJ[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nO(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pG(seq,nZ=2,alpha=0.5,prior=0.5,kA=None):
 seq=list(seq);n=len(seq);s6=len(set(seq))
 s5=(s6 if kA is None else kA);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sr(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nZ,t)+1)]
  for ctx in path:
   sr(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*s5)if s5>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jJ=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if s5>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*s5))
  mY=None;mX=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nZ:
    new_pw=node["log_pe"]
   else:
    if mY is not None:
     node["sum_child"]+=(mX-mY)
    new_pw=nO(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mY,mX=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jJ;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qz(node,depth,nZ=2,prior=0.5):
 if depth==nZ:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jG(seq,tie="min_repr",kQ="overlap",oC=2,cap=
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
  if kQ=="nonoverlap":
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
  if best<oC:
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
def fN(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fN(a,rules)+fN(b,rules)
def e8(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jG(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mV(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pM(seq,alpha0=0.5,oC=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def n4(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[n4(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  cd=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=oC and(not guard or cd>st["tc"][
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
def oe(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gK(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def o4(freq,m,alloc="primary"):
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
def oh(seq,m=None,alloc="primary",eS="asc",r1=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=ji(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if eS=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gK(freq)
 q=o4(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 n6=(list(range(n))if r1 else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in n6:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rR=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rR+math.log2(x_final)
 else:
  total_bits=float(8*(rR+flush))
 stack=list(emitted);dstate=x_final;decoded=[];q7=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   q7[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=q7[slot]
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
 pS=list(reversed(seq))if r1 else list(seq)
 decode_ok=bool(ok and decoded==pS)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rR,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rR-len
  (stack),"decoded":decoded}
def gL(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def oA(seq,table_l=None,alloc="primary",eS="asc",
 r1=False,end_state=None,h5=None,spread=2654435761):
 seq=list(seq);freq=ji(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if eS=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gK(freq)
 q=o4(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gL(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 n6=(list(range(n))if r1 else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in n6:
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
 initial=cur;rR=sum(nb_by_pos)
 if h5 is None:
  h5=r_bits
 total_bits=float(h5+rR)if n else 0.0;stack=list(emitted)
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
 pS=list(reversed(seq))if r1 else list(seq)
 decode_ok=bool(ok and decoded==pS and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rR,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rR if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fW(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fV(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fW(m)
 return q+1+(b-1 if rem<cutoff else b)
def d8(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fW(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def ga(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gK(freq)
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
def jk(ids,og="freq_desc",r0=None,unary="zeros_one"):
 ids=list(ids);freq=ji(ids);order=ga(ids,freq,og)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if r0 is not None:
  m_star=r0
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fV(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fV(r,m_star)for r in occ_ranks]
 codewords={x:d8(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fW(m_star);ok=True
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
def d5(v):
 return 2*(v.bit_length()-1)+1
def d4(v):
 fl=v.bit_length()-1
 return d5(fl+1)+fl
def d6(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fR(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def e1(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def eX(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return e1(fl+1)+suffix
def e5(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def ce(v):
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
def fe(v):
 return"0"*(v-1)+"1"
ib=(("delta",eX,d4),("gamma",
 e1,d5),("omega",e5,d6)
 ,("fibonacci",ce,fR),("unary",fe,
 lambda v:v))
def fq(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fp(bits,pos):
 head,pos=fq(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fr(bits,pos):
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
ej={"delta":fp,"gamma":fq,"omega":
 fr}
def kW(ids,og="freq_desc",offset=0):
 ids=list(ids);freq=ji(ids);order=ga(ids,freq,og)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in ib:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=ej[label](bits,pos)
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
def l6(freq,limit=10,nF=False,ra=False,
 e2=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mV(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gK(freq);rank={x:i for i,x in enumerate(asc)}
 def sW(x):
  return-rank[x]if ra else rank[x]
 sX=[(freq[x],0,sW(x),x)for x in asc]
 sX.sort(key=lambda t:(t[0],t[1],t[2]))
 if e2:
  queue=sorted(sX,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sX)
 for _level in range(used,1,-1):
  qH=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qH.append((a[0]+b[0],1,len(qH),(a,b)))
  merged=sX+qH
  merged.sort(key=lambda t:(t[0],-t[1]if nF else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sA(ids,limit=10,**kw):
 ids=list(ids);freq=ji(ids)
 lengths,feasible,used=l6(freq,limit,**kw);codewords={}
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
oU="\uffffNYT"
def o3(counts,distinct,lZ,jp,f0):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or f0 is not None:
   weight=counts.get(x,0)+(f0 or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jp:
  heap.append((lZ,0,oU,len(distinct),("leaf",oU)))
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
def ka(seq,bitstring,distinct,width,ly,lZ,
 ma,f0):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  r7=(ma or f0 is not None or len(counts)<v)
  root,_paths,rx=o3(counts,distinct,lZ,r7,
   f0)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==oU:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(ly):
    return False,pos,len(bitstring)-pos
   symbol=ly[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rz(seq,lZ=1.0,ma=False,jq="id_asc",
 jZ=False,gm=False,f0=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jZ:
  width=mV(v+1)
 else:
  width=mV(v)
 if jq=="first":
  ly=[]
  for x in seq:
   if x not in ly:
    ly.append(x)
 else:
  ly=list(distinct)
 p4={x:i for i,x in enumerate(ly)};counts={};rows=[];mR=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jK=x in counts;hj=counts.get(x,0)
  if gm:
   counts[x]=hj+1
  r7=(ma or f0 is not None or len(counts)<v)
  _root,paths,rx=o3(counts,distinct,lZ,r7,
   f0)
  if jK:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if f0 is not None or jK or gm:
   code=paths[x]
   if jK:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qB=paths[oU];fixed=format(p4[x],"b").zfill(width)if width else""
   code=qB+fixed;split[0]+=len(qB);split[1]+=width
  if not jK:
   first_bits[x]=len(code)
  cum+=len(code);mR.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jK,hj,code,len(code),cum))
  if not gm:
   counts[x]=hj+1
 bitstring="".join(mR)
 fZ=(ma or f0 is not None or len(counts)<v)
 _root,final_paths,final_depths=o3(counts,distinct,lZ,
  fZ,f0)
 if gm:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=ka(seq,bitstring,distinct,width,
   ly,lZ,ma,f0)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fG(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mV(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;r5=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,oU,v,nyt))
  r5(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pA=c1 or c2
   if pA:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pA))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def kn(seq,i,window,max_len,overlap,jW):
 n=len(seq);pu,best_d=0,0;sl=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sl if overlap else min(sl,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pu or(jW and ell==pu and ell>0):
   pu,best_d=ell,d
   if pu==sl and not jW:
    break
 return pu,best_d
def nV(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jW=False,hD=True,lU=True,f3=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mV(v)if v>1 else 0;lF=(1 if hD else 0)+width
 m9=mV(window)if window>1 else 0
 p9=mV(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,rw=kn(seq,i+1,window,max_len,overlap,jW
    )
   if pP>=ell+1:
    hr=True
  if hr:
   charge=lF;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lU else 0)+m9+p9);cum+=charge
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
def gE(seq,order):
 freq=ji(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gK(freq)
def lN(codes,initial,offset=0,cap=None,py=None,lV=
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
  out.extend(cur);skip=(lV is not None and len(prev)>=lV)
  if not skip:
   if cap is not None and py=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and py=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qo(seq,order="sorted",offset=0,cap=None,py=None,
 lV=None,mw="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gE(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lV is not None and len(w)>=lV:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and py=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and py=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,ry,sq in raw:
  if mw=="fixed_final":
   width=mV(max(2,final_size))
  elif mw=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mV(vv))
  elif mw=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mV(sq+1))
  else:
   width=max(1,mV(sq))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sq),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sq))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lN([e[2]for e in emissions],initial,offset=offset,cap=cap,
  py=py,lV=lV)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bN(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);mr=limit if feasible else mV(m)
 order={x:i for i,x in enumerate(alphabet)}
 sX=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sX)
 for _level in range(mr,1,-1):
  qH=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qH.append((a[0]+b[0],1,len(qH),(a,b)))
  queue=sorted(sX+qH,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def kd(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hn(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jW=False,header_mode="primary",i5=4,qr=15,
 pV=False,le=False,pz=False,hF=False,
 cG=None):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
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
 if pz:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bN(freq,alphabet,qr)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=kd(lengths,alphabet)
  qf={x:codes[x]for x in ll_alphabet if x in codes}
  kV={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pV:
   w_ll=mV(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bN(ll_freq,ll_alphabet,qr)
  if le:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bN(dist_freq,dist_alphabet,qr)
  qf=kd(ll_lengths,ll_alphabet)
  kV=kd(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pz:
  header=3+i5*len(alphabet)
 else:
  lG=(len(ll_alphabet)if cG is None else
   cG)
  header=(3+i5*lG+i5*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kB=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kB.append(qf[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kB.append(qf[("len",ell)])
   kB.append(kV[arg])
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
 kB.append(qf[("eob",)]);bits="".join(kB)
 rev_ll={c:x for x,c in qf.items()}
 qW={c:x for x,c in kV.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qW),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qW:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qW[hit_d]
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
def dx(seq,pos,fS,mode):
 if mode=="single":
  return 0
 if fS:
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
  if fS:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def b1(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def iV(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jW=False,hh="primary",om=4,i5=4
 ,header_mode="primary",qr=15,hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hg=[];sz=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sz.append((start,arg))
  else:
   ou=sz[0][0]if sz else start
   hg.append((ou,list(sz),ell,arg));sz=[]
 if sz:
  hg.append((sz[0][0],list(sz),0,0))
 n_ctx=b1(hh);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fS=True
 for _start,lits,_ell,_d in hg:
  for pos1,sym in lits:
   ctx=dx(seq,pos1-1,fS,hh);fS=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bN(lit_freq[c],distinct,64 if qr is
  None else qr)for c in range(n_ctx)]
 nJ=[kd(lit_lengths[c],distinct)for c in range(n_ctx)]
 m0=sorted({(len(lits),ell)for _s,lits,ell,_d in hg})
 cmd_alphabet=m0+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hg:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bN(cmd_freq,cmd_alphabet,64 if qr is
  None else qr)
 mZ=kd(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(om)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*om;explicit=0;he=[]
 for _s,_lits,ell,d in hg:
  if not ell:
   he.append(None)
   continue
  if om and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;he.append(sym)
  if om:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:om]
 dist_lengths=bN(dist_freq,dist_alphabet,64 if qr
  is None else qr)
 kV=kd(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+i5*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kB=[]
 for idx,(start,lits,ell,d)in enumerate(hg,1):
  pair=(len(lits),ell);rH=cmd_lengths[pair];kB.append(mZ[pair])
  qd=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   qd.append(ln);kB.append(nJ[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pL=0
  if ell:
   sym_d=he[idx-1];pL=dist_lengths[sym_d]
   kB.append(kV[sym_d]);kP=start+len(lits)
   for j in range(ell):
    allocated[kP-1+j]+=(rH+pL)/ell
    covered_counts[seq[kP-1+j]]+=1
  charge=rH+sum(qd)+pL;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rH,
   pL,tuple(qd),sum(qd),charge,payload))
  hk=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);hk+=seq[cs-1:cs-1+ell]
  for x in set(hk):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kB.append(mZ[("eob",)]);bits="".join(kB)
 sL={c:x for x,c in mZ.items()}
 sM=[{c:x for x,c in codes.items()}for codes in nJ]
 qW={c:x for x,c in kV.items()}
 sk=max((len(c)for c in sL),default=0)
 sm=[max((len(c)for c in rev),default=0)for rev in sM]
 qt=max((len(c)for c in qW),default=0)
 def qR(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pJ=[];cA=True
 while True:
  sym,pos2=qR(sL,pos,sk)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hh=="single":
    ctx=0
   elif cA:
    base=0;ctx=(2*base+(len(decoded)%2)if hh=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hh=="primary":
     ctx=base
    elif hh=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cA=False;lit,pos2=qR(sM[ctx],pos,sm[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qR(qW,pos,qt)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pJ):
     ok=False
     break
    d=pJ[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if om:
    pJ=[d]+[x for x in pJ if x!=d];pJ=pJ[:om]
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
def kf(tb,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 s0=sum(tb.get(x,0)for x in alphabet)
 if rest<=0 or s0<=0:
  return q
 raw={x:rest*tb.get(x,0)/s0 for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tb.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oT(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jW=False,om=3,fse_l=4096,hE="fse",
 i5=4,header_mode="primary",qr=15,hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 q4=[];sz=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sz.append((start,arg))
  else:
   ow=sz[0][0]if sz else start
   q4.append((ow,list(sz),ell,arg));sz=[]
 if sz:
  q4.append((sz[0][0],list(sz),0,0))
 f1=[];ju=[]
 for _s,lits,_ell,_d in q4:
  for pos1,sym in lits:
   f1.append(pos1);ju.append(sym)
 lit_n=len(ju);lit_freq=Counter(ju);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kf(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,64 if qr is
   None else qr)
  for pos1,sym in zip(f1,ju):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jj=list(ju);fse_ok=True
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
   x=ju[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[f1[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jj=[]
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
   jj.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jj==ju and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in q4})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in q4);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in q4 if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in q4 if ell);ring=[]
 ring_hits=[0]*om;explicit=0;repeat_n=0;md=[]
 for _s,_lits,ell,d in q4:
  if not ell:
   md.append(None)
   continue
  if om and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  md.append(sym)
  if om:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:om]
 l4={s for s in md if s}
 of_alphabet=([("R",k+1)for k in range(om)if("R",k+1)in l4
  ]+sorted((s for s in l4 if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in md if s)
 limit=64 if qr is None else qr
 ll_lengths=bN(ll_freq,ll_alphabet,limit)
 ml_lengths=bN(ml_freq,ml_alphabet,limit)
 of_lengths=bN(of_freq,of_alphabet,limit)
 qf=kd(ll_lengths,ll_alphabet)
 qv=kd(ml_lengths,ml_alphabet)
 qE=kd(of_lengths,of_alphabet)
 cD=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+i5*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cD)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 q2=0;kS=0;kB=[];jb=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(q4,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=md[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jb
  if ell:
   kP=start+ll
   for j in range(ell):
    allocated[kP-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kP-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;kS+=charge
  q2+=ll_len+ml_len+of_len;kB.append(qf[ll])
  if ell:
   kB.append(qv[ell]);kB.append(qE[of_sym])
  kN=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kN,lit_nb,ll_len,ml_len,
   of_len,charge,kS))
  hk=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hk+=seq[cs-1:cs-1+ell]
  for x in set(hk):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];q2+=eob_len;kB.append(qf[("eob",)])
 bits="".join(kB);payload=lit_bits+q2
 rev_ll={c:x for x,c in qf.items()};rev_ml={c:x for x,c in qv.items()}
 rev_of={c:x for x,c in qE.items()}
 def qR(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nL=list(jj);pos=0;ok=fse_ok;pJ=[]
 while ok:
  sym,pos2=qR(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nL):
   ok=False
   break
  decoded.extend(nL[:ll]);nL=nL[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qR(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qR(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pJ):
    ok=False
    break
   d=pJ[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if om:
   pJ=[d]+[x for x in pJ if x!=d];pJ=pJ[:om]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nL and pos==q2==len(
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
def qi(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jW=False,hO=16,hE="fixed",mm=
 8,header_mode="primary",hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 width_v=max(1,mV(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 q4=[];sz=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sz.append((start,arg))
  else:
   ow=sz[0][0]if sz else start
   q4.append((ow,list(sz),ell,arg));sz=[]
 if sz:
  q4.append((sz[0][0],list(sz),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in q4 for _p,sym in lits)
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def no(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kS=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(q4,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*no(ll);ml_ext=8*no(ell-4)if ell else 0
  qF=hO if ell else 0
  charge=(mm+ll_ext+ml_ext+qF+lit_bits);kS+=charge
  split["token"]+=mm;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qF;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kP=start+ll;per=(mm+ll_ext+ml_ext+qF)/ell
   for j in range(ell):
    allocated[kP-1+j]+=per;covered_counts[seq[kP-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mm,lit_bits,ll_ext,ml_ext,
   qF,charge,kS))
  hk=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hk+=seq[cs-1:cs-1+ell]
  for x in set(hk):
   covering_counts[x]+=1
 payload=kS;decoded=[]
 nL=[sym for _s,lits,_e,_d in q4 for _p,sym in lits];ok=True
 for _start,lits,ell,d in q4:
  ll=len(lits)
  if ll>len(nL):
   ok=False
   break
  decoded.extend(nL[:ll]);nL=nL[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nL)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jU(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jW=False,m4="cheapest",hE="fixed",
 f7="primary",rb="primary",hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 width_v=max(1,mV(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nh=[];sz=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sz.append((start,arg))
  else:
   if sz:
    nh.append((sz[0][0],list(sz),0,0));sz=[]
   nh.append((start,[],ell,arg))
 if sz:
  nh.append((sz[0][0],list(sz),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nh for _p,sym in lits)
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oz(ll):
  if rb=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def i0(ell,d):
  if m4=="copy2":
   return 24,"copy_2"
  if m4=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if f7!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kS=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(nh,1):
  if lits:
   ll=len(lits);tag=8*oz(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kS+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kS))
   hk=[sym for _p,sym in lits]
  else:
   charge,label=i0(ell,d);kS+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kS))
   hk=seq[start-1:start-1+ell]
  for x in set(hk):
   covering_counts[x]+=1
 payload=kS;decoded=[]
 nL=[sym for _s,lits,_e,_d in nh for _p,sym in lits];ok=True
 for _start,lits,ell,d in nh:
  ll=len(lits)
  if ll>len(nL):
   ok=False
   break
  decoded.extend(nL[:ll]);nL=nL[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nL)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qn(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jW=False,m4="cheapest",hE="fixed",
 header_mode="primary",rb="primary",hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 width_v=max(1,mV(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nh=[];sz=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sz.append((start,arg))
  else:
   if sz:
    nh.append((sz[0][0],list(sz),0,0));sz=[]
   nh.append((start,[],ell,arg))
 if sz:
  nh.append((sz[0][0],list(sz),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nh for _p,sym in lits)
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oz(ll):
  if rb=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def i0(ell,d):
  if m4=="medium":
   return 24,"medium_copy"
  if m4=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lr=0
 if header_mode!="excluded":
  lr=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kS=0
 split={"header":lr//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lr//2}
 for idx,(start,lits,ell,d)in enumerate(nh,1):
  if lits:
   ll=len(lits);tag=8*oz(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kS+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kS))
   hk=[sym for _p,sym in lits]
  else:
   charge,label=i0(ell,d);kS+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kS))
   hk=seq[start-1:start-1+ell]
  for x in set(hk):
   covering_counts[x]+=1
 payload=kS;decoded=[]
 nL=[sym for _s,lits,_e,_d in nh for _p,sym in lits];ok=True
 for _start,lits,ell,d in nh:
  ll=len(lits)
  if ll>len(nL):
   ok=False
   break
  decoded.extend(nL[:ll]);nL=nL[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lr+payload;ok=bool(ok and decoded==seq and not nL)
 return{"total":total,"header":lr,"preamble":lr,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nS(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jW=False,qS=4,hE="fixed",header_mode=
 "primary",hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 width_v=max(1,mV(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lq=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kS=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];ol= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;hk=[arg]
  else:
   d=arg;qa=mV(ell)
   if qS>0 and d in ring:
    ol=ring.index(d);charge=4+qa;split["rep_match"]+=charge
   else:
    ol= -1;charge=20+qa;split["explicit_match"]+=charge
   if qS>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qS:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   hk=seq[start-1:start-1+ell]
  kS+=charge
  elements.append((idx,kind,start,ell,d,ol,charge,kS))
  for x in set(hk):
   covering_counts[x]+=1
 payload=kS;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lq+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lq,"preamble":lq,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def ql(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jW=False,sN=32,hE="fixed",header_mode=
 "primary",oC=8,hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 width_v=max(1,mV(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hF:
   raw.append(("literal",i));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sN):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kS=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hT=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hT;split["control"]+=8;split["literal_payload"]+=hT
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   hk=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,kS+charge))
  else:
   _k,start,d,ell=item
   if ell<=oC:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hk=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,kS+charge))
  kS+=charge
  for x in set(hk):
   covering_counts[x]+=1
 payload=kS;decoded=[];ok=True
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
def nR(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jW=False,block=8,hE="fixed",header_mode=
 "primary",match_charge=16,hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 width_v=max(1,mV(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hF:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;r8=len(raw)
 blocks=(r8+block-1)//block if r8 else 0;full_blocks=r8//block
 partial_items=r8%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kS=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iT=block if idx<=full_blocks*block else partial_items
  lT=8.0/iT if iT else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lT
   allocated[start]+=charge;hk=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lT;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hk=seq[start:start+ell]
  kS+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kS if kS!=int(kS)else int(
   kS)))
  for x in set(hk):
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
def nU(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jW=False,block=8,hE="fixed",header_mode=
 "primary",match_charge=16,hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 width_v=max(1,mV(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hF:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kn(seq,i,window,max_len,overlap,jW)
  hr=ell<min_match
  if lazy and not hr and i+1<n:
   pP,_dn=kn(seq,i+1,window,max_len,overlap,jW)
   if pP>=ell+1:
    hr=True
  if hr:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;r8=len(raw)
 blocks=(r8+block-1)//block if r8 else 0;full_blocks=r8//block
 partial_items=r8%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kS=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iT=block if idx<=full_blocks*block else partial_items
  lT=8.0/iT if iT else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lT
   allocated[start]+=charge;hk=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lT;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hk=seq[start:start+ell]
  kS+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kS if kS!=int(kS)else int(
   kS)))
  for x in set(hk):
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
def gD(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def lK(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jW=False,block=8,hE="fixed",header_mode=
 "primary",match_charge=16,hF=False,cE=None):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 width_v=max(1,mV(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hF:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cE if cE else gD(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=kn(chunk,i,eff_w,cap,overlap,jW);hr=ell<min_match
   if lazy and not hr and i+1<len(chunk):
    lb2=cE if cE else gD(i+1)
    pP,_dn=kn(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jW)
    if pP>=ell+1:
     hr=True
   if hr:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hE=="huffman":
  lit_lengths=bN(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 ed=[0]*len(chunks)
 for item in raw:
  ed[item[0]]+=1
 blocks=sum((c+block-1)//block for c in ed)
 full_blocks=sum(c//block for c in ed)
 partial_blocks=sum(1 for c in ed if c%block)
 partial_items=ed[-1]%block if ed else 0;pC=Counter()
 iU=[];lz=[]
 for item in raw:
  ci=item[0];hU=pC[ci];pC[ci]+=1;bi=hU//block
  lz.append((ci,bi))
 iS=Counter(lz);block_starts=[];jL=set()
 for item,key in zip(raw,lz):
  if key not in jL:
   jL.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kS=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 e7=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lT=8.0/iS[lz[idx-1]]
  hy=(16.0/ed[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lT+hy;allocated[start]+=charge
   hk=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lT+hy
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hk=seq[start:start+ell]
  e7[ci]+=base;kS+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),kS if kS!=int(kS)else
   int(kS)))
  for x in set(hk):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rC=(ed[ci]+block-1)//block
  e7[ci]+=8*rC+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),ed[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),e7[ci])for ci in range(len(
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
def mI(of,ring,jH):
 if jH and of in ring:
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
 if jH:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qp(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jW=False,jH=True,hE=
 "huffman",header_mode="primary",k5=0,hF=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 p4={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mV(v))if v>1 else 1
 kD=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kD):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hF:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,p4[block[i]],None
     ))
    i+=1
    continue
   ell,d=kn(block,i,window,max_len,overlap,jW)
   hr=ell<min_match
   if lazy and not hr and i+1<len(block):
    pP,_dn=kn(block,i+1,window,max_len,overlap,jW)
    if pP>=ell+1:
     hr=True
   if hr:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,p4[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mI(d,ring,jH);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 ec=[0]*len(kD)
 for item in raw:
  ec[item[0]]+=1
 hJ=[];e3=[];block_headers=[]
 for bi in range(len(kD)):
  items=[r for r in raw if r[0]==bi];nY=Counter(r[9]for r in items)
  qb=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hz(nY);ll,_,_=hz(qb)
  hJ.append(ml);e3.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nY)+4*len(qb))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kS=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 e6=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hE=="fixed":
   nX=width_v
  else:
   nX=hJ[bi][sym]
  jr=e3[bi][ls]if ls is not None else 0
  k4=extra+(k5 if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nX;split["length_tree"]+=jr
  split["extra_offset"]+=k4;iO=nX+jr+k4
  element_bases.append(iO)
  hy=(block_headers[bi]/ec[bi]if ec[
   bi]else 0.0)
  charge=iO+hy
  if kind=="literal":
   allocated[start]+=charge;hk=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hk=seq[start:start+ell]
  e6[bi]+=iO;kS+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),kS if kS!=int(
   kS)else int(kS)))
  for x in set(hk):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kD):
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
     if jH:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jH:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),ec[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),e6[bi])for bi in range(len(
  kD)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kD),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hJ),"length_distinct":sum(
  len(x)for x in e3),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def b2(sO):
 bits=bin(sO+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kE(seq,block_size=4096,s1=True,s3=True,s4=True
 ,e9=False,group_size=50,header_mode="primary",je=
 False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq))
 kD=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];so=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hx=0;kS=0.0;decoded=[];ok=True
 for bi,block in enumerate(kD):
  base=bi*block_size;eU=gK(set(block));sent=jO(block)
  if e9:
   alphabet=[sent]+eU
  else:
   alphabet=eU+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if s1:
   ext=block+[sent];order=cb([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   i1=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   i1=[base+j for j in range(len(block))]
  if s3:
   mtf=lX(last,alphabet)
  else:
   mtf=[]
  so.extend(mtf)
  dU=([ln for val,ln in sP(mtf)if val==0]if s3
   else[])
  zero_runs.extend(dU);coded=[]
  if s3:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and s4:
     sO=1
     while j+sO<len(mtf)and mtf[j+sO]==0:
      sO+=1
     cover=tuple(range(j,j+sO))
     for sym in b2(sO):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sO
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;iY=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;iY=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if je:
   width=max(1,mV(iY))if iY>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    iY)}
   mj=0
  else:
   lengths=bN(freq,list(range(iY)),20);mj=5
   qN=lengths[0]
   for sym in range(iY):
    mj+=1+2*abs(lengths[sym]-qN);qN=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(iY))
  groups= -(-len(coded)//group_size);hx+=groups;gc=3+15+groups
  jm=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  kO=sum(lengths[sym]for sym,_k,_c in coded)
  qG=(jm+gc+mj);block_headers.append(jm)
  block_overheads.append(qG);split["block_header"]+=jm
  split["selector"]+=gc;split["table_header"]+=mj
  split["coded"]+=kO
  per_block.append((bi,len(block),a_size,primary_index,len(
   dU),len(coded),groups,qG+kO))
  spread=(qG+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qG/len(coded);kS+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),kS if kS!=int(kS)else
    int(kS)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oo=set()
   for j in cover:
    pos=i1[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oo.add(seq[pos])
   for x in oo:
    covering_counts[x]+=1
  if s3:
   for j,v in enumerate(mtf):
    if v==0 and i1[j]is not None:
     covered_counts[seq[i1[j]]]+=1
  sX=[sym for sym,_k,_c in coded]
  if je:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sX)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=kd(lengths,list(range(iY)))
   bitstr="".join(codes[sym]for sym in sX)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sX or consumed!=kO:
   ok=False
  if s3:
   sp=[];sz=[]
   for sym in got:
    if sym==eob:
     break
    if s4 and sym in(0,1):
     sz.append(sym)
     continue
    if sz:
     sO=sum((d+1)*(1<<k)for k,d in enumerate(sz))
     sp.extend([0]*sO);sz=[]
    sp.append(0 if sym==0 else sym-1)
   if sz:
    sO=sum((d+1)*(1<<k)for k,d in enumerate(sz))
    sp.extend([0]*sO)
   lst=list(alphabet);p8=[]
   for idx in sp:
    x=lst[idx];p8.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   p8=[alphabet[sym]for sym in got if sym!=eob]
  if s1:
   starts={}
   for pos,x in enumerate(sorted(p8,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in p8:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   m3=[];idx=primary_index
   for _ in range(len(p8)):
    m3.append(p8[idx]);idx=lf[idx]
   sI=m3[::-1];mS=sI[:-1]
   if sI!=ext:
    ok=False
  else:
   mS=p8
  if mS!=block:
   ok=False
  decoded.extend(mS)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kD),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":so,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hx,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dS(value):
 return 8*(-(-max(1,value.bit_length())//7))
def tc(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jW=False,qS=4,dd=
 False,cO=True,kJ="choice",container_mode=
 "primary",f2=2):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 wlit=max(1,mV(v))if v else 0
 kL=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;kS=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kL):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=kn(chunk,i,window,max_len,overlap,jW)
   hr=ell<min_match
   if lazy and not hr and i+1<m:
    pP,_dn=kn(chunk,i+1,window,max_len,overlap,jW)
    if pP>=ell+1:
     hr=True
   if hr:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mm=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=f2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qa=mV(ell)
    if qS>0 and arg in ring:
     slot=ring.index(arg);charge=4+qa;tkind="rep_match"
    else:
     slot= -1;charge=20+qa;tkind="explicit_match"
    if qS>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qS:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mm+=charge
  props=8 if(cO or ci==0)else 0;jw=40+props
  hI=mm+32;gk=24;fg=m*wlit
  if kJ=="uncompressed":
   choice="uncompressed"
  elif kJ=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jw+hI<=gk+
    fg else"uncompressed")
  if dd or ci==0:
   reset="dict+state+props"
  elif cO:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   jm=jw;hT=hI
  else:
   jm=gk;hT=fg;reset="uncompressed"
  chunk_headers+=jm;chunk_payloads+=hT
  sR=(gk+fg-jm-hT)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jm,hT,sR))
  counts[choice+"_chunk"]+=1;spread=jm/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kX=32/m
   for t in range(m):
    allocated[base+t]+=kX
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;kS+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kS))
    element_bases.append(charge);hk=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(hk):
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
   kS+=hT
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hT,kS))
   element_bases.append(hT)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kH=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kH)//8
  )
 varints=(dS(1),dS(unpadded),dS(n)
  )
 nD=8+sum(varints);lx=nD+(-nD)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kH,"index":lx,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kL),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eo=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
du=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dt=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cQ=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cX(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(eo)-1):
  if eo[idx]<=ml<eo[idx+1]:
   return(257+idx,eo[idx],du[idx])
 return 285,258,0
def ck(of):
 of=min(max(of,1),32768)
 for idx in range(len(dt)-1):
  if dt[idx]<=of<dt[idx+1]:
   return(idx,dt[idx],cQ[idx])
 return(29,dt[29],cQ[29])
def mG(lengths):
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
def nw(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jW=False,kC="dynamic",container_mode="primary",
 jy=None,cF=0):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 wlit=max(1,mV(v))if v else 0
 if jy:
  chunks=[seq[i:i+jy]for i in range(0,n,jy)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kS=0;decoded=[];ok=True;pU=tuple(0 for _ in range(286))
 la=tuple(0 for _ in range(30));pT=tuple(0 for _ in range(19))
 nq=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jy if jy else 0);m=len(chunk)
  eW=gK(set(chunk))
  sym_of={x:i for i,x in enumerate(eW)};raw=[]
  if kC=="stored":
   raw=[]
  elif kC=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kn(chunk,i,window,max_len,overlap,jW);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pP,_dn=kn(chunk,i+1,window,max_len,overlap,jW
      )
     if pP>=ell+1:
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
    ll_freq[cX(ell)[0]]+=1;dist_freq[ck(arg)[0]]+=1
  if kC!="stored":
   ll_freq[256]+=1
  if kC in("dynamic","static"):
   hG=bN(ll_freq,list(range(286)),15)
   eY=bN(dist_freq,list(range(30)),15)
  elif kC=="fixed":
   hG={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eY={x:5 for x in range(30)}
  else:
   hG={x:0 for x in range(286)};eY={x:0 for x in range(30)}
  se=[hG[x]for x in range(286)]
  na=[eY[x]for x in range(30)]
  if kC in("dynamic","static"):
   rle=mG(se+na);rG=Counter(sym for sym,_t,_e in rle)
   hd=bN(rG,list(range(19)),7)
   table=sum(hd[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kC=="fixed":
   rle=[];hd={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hd={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pU=tuple(se);la=tuple(na)
   pT=tuple(hd[x]for x in range(19));nq=list(rle)
  mm=0;lW=0;hK=0
  if kC=="stored":
   mm=m*wlit;kS+=mm
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mm,
    kS))
   element_bases.append(mm)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hG[sym_of[arg]];lW+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cX(ell);dsym,_db,dextra=ck(arg)
     charge=(hG[lsym]+lextra+eY[dsym]+dextra);hK+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hk=chunk[start:start+ell]
     for x in set(hk):
      covering_counts[x]+=1
     for x in hk:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mm+=charge;kS+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kS))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pR=(0 if kC=="stored"else hG[256])
  if kC!="stored":
   kS+=pR
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pR,
    kS))
   element_bases.append(pR);counts["eob"]+=1
  if kC=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mm+pR))%8
  gzip_header=80+cF;trailer=64;gg=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gg=0
  hL=(gzip_header+block_header+gg+mm+
   pR+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gg;split["tokens"]+=mm;split["eob"]+=pR
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lW+hK,lW,hK
   ,gzip_header,block_header,gg,mm,pR,padding,
   trailer,hL))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pU
  ,"dist_lengths":la,"cl_lengths":pT,"rle":nq,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oR(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jW=False,kC="dynamic",container_mode="primary",
 jy=None,cF=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 wlit=max(1,mV(v))if v else 0
 if jy:
  chunks=[seq[i:i+jy]for i in range(0,n,jy)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kS=0;decoded=[];ok=True;pU=tuple(0 for _ in range(286))
 la=tuple(0 for _ in range(30));pT=tuple(0 for _ in range(19))
 nq=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jy if jy else 0);m=len(chunk)
  eW=gK(set(chunk))
  sym_of={x:i for i,x in enumerate(eW)};raw=[]
  if kC=="stored":
   raw=[]
  elif kC=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kn(chunk,i,window,max_len,overlap,jW);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pP,_dn=kn(chunk,i+1,window,max_len,overlap,jW
      )
     if pP>=ell+1:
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
    ll_freq[cX(ell)[0]]+=1;dist_freq[ck(arg)[0]]+=1
  if kC!="stored":
   ll_freq[256]+=1
  if kC in("dynamic","static"):
   hG=bN(ll_freq,list(range(286)),15)
   eY=bN(dist_freq,list(range(30)),15)
  elif kC=="fixed":
   hG={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eY={x:5 for x in range(30)}
  else:
   hG={x:0 for x in range(286)};eY={x:0 for x in range(30)}
  se=[hG[x]for x in range(286)]
  na=[eY[x]for x in range(30)]
  if kC in("dynamic","static"):
   rle=mG(se+na);rG=Counter(sym for sym,_t,_e in rle)
   hd=bN(rG,list(range(19)),7)
   table=sum(hd[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kC=="fixed":
   rle=[];hd={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hd={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pU=tuple(se);la=tuple(na)
   pT=tuple(hd[x]for x in range(19));nq=list(rle)
  mm=0;lW=0;hK=0
  if kC=="stored":
   mm=m*wlit;kS+=mm
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mm,
    kS))
   element_bases.append(mm)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hG[sym_of[arg]];lW+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cX(ell);dsym,_db,dextra=ck(arg)
     charge=(hG[lsym]+lextra+eY[dsym]+dextra);hK+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hk=chunk[start:start+ell]
     for x in set(hk):
      covering_counts[x]+=1
     for x in hk:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mm+=charge;kS+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kS))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pR=(0 if kC=="stored"else hG[256])
  if kC!="stored":
   kS+=pR
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pR,
    kS))
   element_bases.append(pR);counts["eob"]+=1
  if kC=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mm+pR))%8
  zlib_header=16+cF;trailer=32;gg=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gg=0
  hL=(zlib_header+block_header+gg+mm+
   pR+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gg;split["tokens"]+=mm;split["eob"]+=pR
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lW+hK,lW,hK
   ,zlib_header,block_header,gg,mm,pR,padding,
   trailer,hL))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pU
  ,"dist_lengths":la,"cl_lengths":pT,"rle":nq,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rq(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jW=False,kC="dynamic",container_mode="primary",
 jy=None,cF=0):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 wlit=max(1,mV(v))if v else 0
 if jy:
  chunks=[seq[i:i+jy]for i in range(0,n,jy)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 kS=0;decoded=[];ok=True;pU=tuple(0 for _ in range(286))
 la=tuple(0 for _ in range(30));pT=tuple(0 for _ in range(19))
 nq=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jy if jy else 0);m=len(chunk)
  eW=gK(set(chunk))
  sym_of={x:i for i,x in enumerate(eW)};raw=[]
  if kC=="stored":
   raw=[]
  elif kC=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kn(chunk,i,window,max_len,overlap,jW);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pP,_dn=kn(chunk,i+1,window,max_len,overlap,jW
      )
     if pP>=ell+1:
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
    ll_freq[cX(ell)[0]]+=1;dist_freq[ck(arg)[0]]+=1
  if kC!="stored":
   ll_freq[256]+=1
  if kC in("dynamic","static"):
   hG=bN(ll_freq,list(range(286)),15)
   eY=bN(dist_freq,list(range(30)),15)
  elif kC=="fixed":
   hG={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eY={x:5 for x in range(30)}
  else:
   hG={x:0 for x in range(286)};eY={x:0 for x in range(30)}
  se=[hG[x]for x in range(286)]
  na=[eY[x]for x in range(30)]
  if kC in("dynamic","static"):
   rle=mG(se+na);rG=Counter(sym for sym,_t,_e in rle)
   hd=bN(rG,list(range(19)),7)
   table=sum(hd[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kC=="fixed":
   rle=[];hd={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hd={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pU=tuple(se);la=tuple(na)
   pT=tuple(hd[x]for x in range(19));nq=list(rle)
  mm=0;lW=0;hK=0
  if kC=="stored":
   mm=m*wlit;kS+=mm
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mm,
    kS))
   element_bases.append(mm)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hG[sym_of[arg]];lW+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cX(ell);dsym,_db,dextra=ck(arg)
     charge=(hG[lsym]+lextra+eY[dsym]+dextra);hK+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hk=chunk[start:start+ell]
     for x in set(hk):
      covering_counts[x]+=1
     for x in hk:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mm+=charge;kS+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kS))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pR=(0 if kC=="stored"else hG[256])
  if kC!="stored":
   kS+=pR
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pR,
    kS))
   element_bases.append(pR);counts["eob"]+=1
  if kC=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mm+pR))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cF if mi==0 else 0;gg=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gg=0
  hL=(local_header+central_directory+eocd+extra+block_header+
   gg+mm+pR+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gg;split["tokens"]+=mm;split["eob"]+=pR
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lW+hK,lW,hK
   ,local_header,block_header,gg,mm,pR,padding,
   central_directory,eocd,extra,hL))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pU
  ,"dist_lengths":la,"cl_lengths":pT,"rle":nq,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if kC=="stored"else 8)}
il=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def iz(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(il,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fD(header):
 return sum(header)
def rc(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",k1=None):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if k1:
  chunks=[seq[i:i+k1]for i in range(0,n,k1)]or[[]]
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
 fP=0;i8=0
 if fmt in("pax","longname"):
  fP=1;i8=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 dX=0;fI=0;eV=0;jm=0;dY=0
 kS=0;decoded=[];ok=True;hu=None;lc=0;qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   q9=m*wlit;data_bytes=dict_bytes+(q9+7)//8;data_bits=q9
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  g9=((data_bytes+511)//512)*512 if data_bytes else 0
  mT=g9-data_bytes
  hdr=iz(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hu=hdr;lc=data_bytes
  jm+=4096;dY+=8*g9;dX+=data_bits
  fI+=byte_pad;eV+=mT;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=g9//512
  oa.append((ei,m,fmt,data_mode,m,4096,8*g9,8*mT+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   kS+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 pQ=8*512*end_blocks
 subtotal_bytes=512*fP+(512 if fP else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in oa)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jE=8*record_bytes;k4=8*i8;nm=len(chunks)
 split={"header_name":800*nm,"header_rest":3296*nm,
  "extra_entry":k4,"data_bits":dX,"dictionary":8*
  dict_bytes*nm if data_mode=="dictionary"else 0,"byte_padding":
  fI,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in oa)),"end_blocks":pQ,"record_padding":
  jE}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dX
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
 checksum=fD(hu)if hu else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":nm,
  "chunk_size":k1 or 0,"window":blocking,"per_chunk":tuple(
  oa),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dY,"packed_bytes":
  dY//8,"metadata":{"bytes":total_bytes,"pack":nm,
  "unpack":end_blocks,"files":nm+fP,"name_bytes":len(
  name)},"lit_bits":dX,"rep_bits":fI,"exp_bits":
  split["block_padding"],"uncomp_bits":jE,"files":nm+
  fP,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":lc,
  "data_blocks_bytes":((lc+511)//512)*512 if lc else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gr=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gw(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mE(fmt,lt,qx):
 total=lt+qx+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eG(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def m6(seq,fmt="newc",trailer=True,archive_block=512,n3=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 k1=None):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if k1:
  chunks=[seq[i:i+k1]for i in range(0,n,k1)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  name=b"x"
 elif n3=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 dX=0;fI=0;kS=0;decoded=[];ok=True;qL=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 ld=();lc=0;jc=0;e0=0;subtotal_bytes=0
 def i8(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def mL(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=i8(kind)
  hdr,_vals=gw(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mE(fmt,len(hdr),len(ename));dpad=eG(fmt,len(edata))
  sZ=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sZ
  subtotal_bytes+=sZ;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  mL(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  hdr,vals=gw(name,data_bytes,fmt=fmt,check=check)
  npad=mE(fmt,len(hdr),len(name));dpad=eG(fmt,data_bytes)
  if ei==0:
   ld=vals;lc=data_bytes;jc=check;e0=dpad
  si=6 if fmt!="binary"else 2;split["header_magic"]+=8*si
  split["header_fields"]+=8*(len(hdr)-si);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  i4=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=i4
  dX+=data_bits;fI+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oa.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 if extra_entry=="hardlink":
  mL("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gw(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mE(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  iC=(-subtotal_bytes)%archive_block
 else:
  iC=0
 split["archive_padding"]=8*iC;total=sum(split.values())
 hT=dX
 if container_mode=="data_only":
  total=hT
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
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nm=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nm,"chunk_size":k1 or 0,"window":archive_block,
  "per_chunk":tuple(oa),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(lc+e0),
  "packed_bytes":lc+e0,"metadata":{"bytes":
  total_bytes,"pack":nm,"unpack":1 if trailer else 0,"files":
  nm+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dX,"rep_bits":fI,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  nm+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jc,"check_hex":"%08x"%jc,
  "data_bytes":lc,"data_padded_bytes":lc+e0,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":iC,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":ld,
  "header_hex":tuple("%08x"%x for x in ld),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":oa[0][5]//8 if oa else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
j1=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mC=b"!<arch>\n";ek=b"!<thin>\n"
def kb(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gu(data_bytes):
 return data_bytes%2
def rA(seq,fmt="primary",n3="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",k1=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if k1:
  chunks=[seq[i:i+k1]for i in range(0,n,k1)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="x/"
 elif n3=="no_slash":
  member_name="identifiers"
 elif n3=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 dX=0;fI=0;kS=0;decoded=[];ok=True;qL=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 ld=();fT=();lc=0;e0=0;k6=()
 fQ=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mM(jV):
  nonlocal k6,fQ
  hdr,vals,renders=kb("//",len(jV),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gu(len(jV));sZ=60+len(jV)+dpad
  split["extra_member"]+=8*sZ;counts["extra_member"]+=1;k6=vals
  fQ=renders
 if fmt=="gnu"or n3=="long":
  mM((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=kb("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;k6=vals
  fQ=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
   name_field="#1/11";mf=data_bytes+11;split["extra_member"]+=88
   dpad=gu(mf)
  elif fmt=="gnu"or n3=="long":
   name_field="/0";mf=data_bytes;dpad=gu(data_bytes)
  else:
   name_field=member_name;mf=data_bytes;dpad=gu(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=kb(name_field,mf,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   ld=vals;fT=renders;lc=data_bytes;e0=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dX+=data_bits
  fI+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  oa.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 total=sum(split.values());hT=0 if fmt=="thin"else dX
 if container_mode=="data_only":
  total=hT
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
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nm=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nm,"chunk_size":k1 or 0,"window":68,"per_chunk":tuple(
  oa),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else lc)+
  e0),"packed_bytes":(0 if fmt=="thin"else lc)+
  e0,"metadata":{"bytes":total_bytes,"pack":nm,
  "unpack":extra_n,"files":nm+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dX,"rep_bits":fI,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":nm+
  extra_n,"extra_n":extra_n,"archive_blocks":nm+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":lc,"check_hex":str(
  lc).ljust(10),"data_bytes":lc,"data_padded_bytes":
  lc+e0,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":e0,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":ld,
  "header_hex":fT,"trailer_vals":k6,"trailer_hex":
  fQ,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
es=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dv=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mK(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gJ(value):
 return len(mK(value))
def kr(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kq(fields):
 size=len(fields);body=mK(size)+fields;crc=kr(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dM(solid=False):
 fields=(mK(1)+mK(0)+mK(1 if solid else 0))
 return kq(fields)
def eM():
 fields=(mK(5)+mK(0)+mK(0))
 return kq(fields)
def dL(name,data_bytes,rj=None):
 if rj is None:
  rj=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rj,32,0,2,len(name_b))
 fields=b"".join(mK(x)for x in vals)+name_b;block,crc,size=kq(fields)
 renders=tuple(tuple(mK(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gJ(size)),("type",1),(
  "header_flags",1),("data_size",gJ(data_bytes)),("file_flags",
  1),("unpacked_size",gJ(rj)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gJ(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qP(seq,rar4=False,solid=False,extra_block=None,n3=
 "primary",container_mode="primary",data_mode="wlit",k1=None,
 gf=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if k1 or gf:
  size=k1 or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="x"
 elif n3=="long":
  member_name="a"*101
 elif n3=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 dX=0;fI=0;kS=0;decoded=[];ok=True;qL=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 ja={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*ja[extra_block];counts["extra_member"]+=1
 first={};s9=len(chunks)if gf else 1;ot=7 if rar4 else 8
 lQ=13 if rar4 else 8;split["signature"]+=8*ot*s9
 split["main_header"]+=8*lQ*s9;split["end_header"]+=64*s9
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  directory=n3=="directory";stored=0 if directory else data_bytes
  rj=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dL(member_name,stored,
   rj)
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
  dX+=data_bits;fI+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oa.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 total=sum(split.values())
 hT=0 if n3=="directory"else dX
 if container_mode=="data_only":
  total=hT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  ne=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in ne)
  for k in ne:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nm=len(chunks);total_bytes=total//8
 main_block,main_crc,lS=dM(solid)
 nk,rV,nl=eM()
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nm,"chunk_size":(k1 or 4096)if(k1 or
  gf)else 0,"window":51,"per_chunk":tuple(oa),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":nm,"unpack":extra_n,
  "files":nm+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dX,"rep_bits":fI,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":nm+extra_n,"extra_n"
  :extra_n,"archive_blocks":nm+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mK(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+nm+extra_n+(2*(s9-1)if gf else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,lS,rV,nl),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,nl,rV),
  "trailer_hex":tuple(tuple(mK(x))for x in(5,0,0)),"magic":
  dv if rar4 else es,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
el=tuple(b"MSCF")
def pa(value):
 return int(value).to_bytes(2,"little")
def pb(value):
 return int(value).to_bytes(4,"little")
def px(seq,gj=0,reserved_area=False,oc=False,
 set_id=0,nC=0,n3="primary",container_mode="primary",
 data_mode="wlit",k1=None,jf=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1 or jf
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="x"
 elif n3=="long":
  member_name="a"*101
 elif n3=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=n3=="directory";files=len(chunks)
 folders=files if jf else 1
 i8=12 if reserved_area else 24 if oc else 0
 extra_n=1 if reserved_area else 2 if oc else 0
 flags=0x0004 if reserved_area else 0x0003 if oc else 0
 coff_files=36+i8+8*folders;hc=16+len(member_name)+1
 data_start=coff_files+hc*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oa=[];kK=[];dX=0
 fI=0;kS=0;decoded=[];ok=True;qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dX+=data_bits;fI+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oa.append((ei,m,"cab",data_mode,m,8*hc,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 total_blocks=sum(r["blocks"]for r in kK)
 h6=sum(r["stored"]for r in kK)
 total_bytes=data_start+h6+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jf:
  for row in kK:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bW=[r["blocks"]for r in kK]if jf else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if oc else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dX,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fI}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hT=0 if directory else dX
 if container_mode=="data_only":
  total=hT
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
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0]
 jd=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nC,folder_starts[0],total_blocks,gj,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pb(total_bytes)),tuple(pb(
  coff_files)),tuple(pb(folder_starts[0])),tuple(pa(
  total_blocks)),tuple(pa(gj)),tuple(pb(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(oa)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pb(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  h6,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,jd,jd,first["blocks"]),
  "trailer_hex":(tuple(pb(0)),tuple(pa(jd)),tuple(
  pa(jd))),"magic":el,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hc,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gj
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bW),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
ru=(0x60,0xEA)
def o8(value):
 return int(value).to_bytes(2,"little")
def o9(value):
 return int(value).to_bytes(4,"little")
def o7(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pq(seq,method=0,nr=None,extended=False,dT=0
 ,file_comment=0,n3="primary",container_mode="primary",data_mode=
 "wlit",k1=None):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="x"
 elif n3=="long":
  member_name="a"*101
 elif n3=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gW="identifiers.arj";directory=n3=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lR={"volume":0x04,"chapter":0x08}.get(nr,0)
 file_flags=0x01 if nr=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if dT else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gW)+1+dT+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oa=[];kK=[];dX=0
 fI=0;kS=0;decoded=[];ok=True;qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dX+=data_bits;fI+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oa.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 h6=sum(r["stored"]for r in kK)
 total_bytes=main_block+files*file_block+h6+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gW),"main_name_nul":8
  ,"main_comment":8*dT,"main_comment_nul":8,"main_crc":32,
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
  directory else dX,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fI,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hT=0 if directory else dX
 if container_mode=="data_only":
  total=hT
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
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0];archive_blocks=files+2
 lP=(o8(0xEA60)+o8(30)+bytes([30,11,1,2,lR,0,
  2,0])+o9(0)+o9(0)+o9(total_bytes)+o9(0)+
  o8(0)+o8(0)+bytes([0,0]))
 assert len(lP)==34
 main_crc=o7(lP+gW.encode()+b"\x00"+b"c"*
  dT+b"\x00")
 k8=(o8(0xEA60)+o8(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+o9(0)+o9(first["stored"])+
  o9(first["stored"])+o9(o7(first["payload"]))+o8
  (0)+o8(0x20)+o8(0))
 assert len(k8)==34
 file_crc=o7(k8+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lR,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  o7(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lP),tuple(gW.encode()),(0,),tuple(
  o9(main_crc)),tuple(k8),tuple(member_name.encode()),(0,),
  tuple(o9(file_crc)),tuple(o8(0xEA60)+o8(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(oa),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(o9(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  h6,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lR,file_flags),"trailer_hex":(
  tuple(o8(0xEA60)),tuple(o8(0)),tuple(o9(main_crc))),
  "magic":ru,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lR,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
ik="-lh0-"
def pg(value):
 return int(value).to_bytes(2,"little")
def pj(value):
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
def fv(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qc(seq,method="-lh0-",level=1,fO=None,n3=
 "primary",container_mode="primary",data_mode="wlit",k1=None):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="x"
 elif n3=="long":
  member_name="a"*101
 elif n3=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=n3=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fv(fO)
 extra_n=1 if fO else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cH=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 kK=[];dX=0;fI=0;kS=0;decoded=[];ok=True
 qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dX+=data_bits;fI+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oa.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 h6=sum(r["stored"]for r in kK)
 total_bytes=files*header_block+h6+1;r4=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*r4*files,"os_id":8*r4*files,"extended_size":16*r4*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dX,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fI,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hT=0 if directory else dX
 if container_mode=="data_only":
  total=hT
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
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0];archive_blocks=files+1
 crc16=km(first["payload"])
 body=(method.encode()+pj(first["stored"])+pj(first["stored"]
  )+pj(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pg(crc16)+b"U"+pg(len(extended_data)))
 assert len(body)==cH;checksum=sum(body)%256
 mf=(pg(cH)if level==2 else bytes([
  cH]))
 header_bytes=(mf+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cH,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mf),(checksum,),tuple(method.encode()),tuple(
  pj(first["stored"])),tuple(member_name.encode()),tuple(pg(
  crc16)),(0x55,)if level else(),tuple(pg(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(oa),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h6,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pg(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
ig=2;ie=0x1A
def o5(value):
 return int(value).to_bytes(2,"little")
def o6(value):
 return int(value).to_bytes(4,"little")
def kc(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pp(seq,method=2,n3="primary",container_mode="primary",
 data_mode="wlit",k1=None):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="x"
 elif n3=="long13":
  member_name="a"*13
 elif n3=="truncated":
  member_name=("a"*101)[:13]
 elif n3=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 k7=member_name[:13];su=13-len(k7)
 directory=n3=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oa=[];kK=[];dX=0
 fI=0;kS=0;decoded=[];ok=True;qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dX+=data_bits;fI+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oa.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 h6=sum(r["stored"]for r in kK)
 total_bytes=files*header_block+h6+2
 split={"marker":8*files,"method":8*files,"filename":8*len(k7)*
  files,"nul_padding":8*su*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dX,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fI,
  "end_marker":16}
 total=sum(split.values());hT=0 if directory else dX
 if container_mode=="data_only":
  total=hT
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
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0];archive_blocks=files+1
 crc16=kc(first["payload"]);field=k7.encode()+bytes(su)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+o6(first["stored"])+
  o5(0x0021)+o5(0)+o5(crc16)+o6(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,k7,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(k7),su,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(o6(first["stored"
  ])),tuple(o5(0x0021)),tuple(o5(crc16)),tuple(o6(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(oa),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h6,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,su,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(o5(crc16))),"magic":(
  0x1A,method),"namesize":len(k7),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(k7),su),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
im=0;o2=0xFDC4A7DC
def pm(value):
 return int(value).to_bytes(2,"little")
def pn(value):
 return int(value).to_bytes(4,"little")
def kx(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def ky(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rr(seq,method=0,n3="primary",container_mode="primary",
 data_mode="wlit",k1=None,dT=0,fM=0,
 s8=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="x"
 elif n3=="long13":
  member_name="a"*13
 elif n3=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 k7=member_name[:13];su=13-len(k7);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if dT else 0)+(1 if fM else 0)+(1 if
  s8 else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oa=[];kK=[];dX=0
 fI=0;kS=0;decoded=[];ok=True;qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dX+=data_bits;fI+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oa.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 h6=sum(r["stored"]for r in kK)
 i8=dT+files*(fM+s8)
 total_bytes=archive_block_bytes+dT+files*header_block+i8\
  -dT+h6
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(k7)*files,
  "nul_padding":8*su*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  i8,"data_bits":0 if directory else dX,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fI}
 total=sum(split.values());hT=0 if directory else dX
 gV=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 k0=tuple(k for k in split if k not in gV and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gV)
  for k in gV:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in k0)
  for k in k0:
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
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0];archive_blocks=files+1
 crc16=kx(first["payload"]);field=k7.encode()+bytes(su)
 assert len(field)==13;first_offset=archive_block_bytes+dT;offsets=[]
 pos=first_offset
 for r in kK:
  offsets.append(pos);pos+=header_block+s8+fM+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kx(first["payload"])
 crc32=ky(first["payload"])
 bT=archive_block_bytes if dT else 0
 cC=(offsets[0]+header_block+s8 if fM else
  0)
 next_offset=offsets[1]if files>1 else 0
 fH=(pn(o2)+pn(first_offset)+pn(0)+
  bytes([2,10])+pn(bT)+pm(dT)+
  bytes(12)+bytes(2))
 assert len(fH)==34
 i4=(pn(o2)+pn(next_offset)+pn(offsets[0
  ])+pm(0x0021)+pm(0)+pm(crc16)+pn(first["stored"
  ])+pn(first["stored"])+bytes([2,10,deleted,0])+pn(
  cC)+pm(fM)+field+bytes([s8,0])+
  pn(crc32)+bytes(1))
 assert len(i4)==header_block;header_bytes=fH+i4
 checksum=crc16
 header_vals=(o2,first_offset,0,2,10,bT,
  dT,12,o2,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cC,
  fM,k7,s8,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(k7),su,13,method)
 header_hex=(tuple(pn(o2)),tuple(pn(first_offset)),
  tuple(pn(0)),(2,),(10,),tuple(pn(bT)),
  tuple(pm(dT)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pn(o2)),tuple(pn(next_offset)),tuple(pn(
  offsets[0])),tuple(pm(0x0021)),tuple(pm(0)),tuple(pm(
  crc16)),tuple(pn(first["stored"])),tuple(pn(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pn(cC)),tuple(
  pm(fM)),tuple(field),(s8,),(0,),tuple(pn(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(oa),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h6,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,su,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pm(crc16))),"magic":(
  o2,),"namesize":len(k7),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(k7),su),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
j6=b"PACK"
def pk(value):
 return int(value).to_bytes(4,"little")
def qJ(seq,n3="primary",container_mode="primary",data_mode=
 "wlit",k1=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="x"
 elif n3=="long56":
  member_name="a"*56
 elif n3=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 k7=member_name[:56];su=56-len(k7);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 kK=[];dX=0;fI=0;kS=0;decoded=[];ok=True
 qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dX+=data_bits;fI+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oa.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 h6=sum(r["stored"]for r in kK);i8=0
 total_bytes=archive_block_bytes+h6+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(k7)*files,"nul_padding":8*su*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dX,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fI}
 total=sum(split.values());hT=dX
 gV=("magic","directory_offset","directory_length")
 k0=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gV)
  for k in gV:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k0)
  for k in k0:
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
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0];archive_blocks=files+1
 field=k7.encode()+bytes(su);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kK:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kK:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fH=(j6+pk(dir_offset)+pk(dir_length))
 assert len(fH)==12
 i4=(field+pk(offsets[0])+pk(first["stored"]))
 assert len(i4)==header_block;header_bytes=fH+i4
 header_vals=("PACK",dir_offset,dir_length,k7,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  k7),su,56,0,layout,data_mode)
 header_hex=(tuple(j6),tuple(pk(dir_offset)),tuple(pk
  (dir_length)),tuple(field),tuple(pk(offsets[0])),tuple(pk(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(oa),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h6,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,su,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  k7),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(k7),su),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
j8=b"PWAD"
def pl(value):
 return int(value).to_bytes(4,"little")
def rl(seq,n3="primary",lO="primary",container_mode=
 "primary",data_mode="wlit",k1=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="X"
 elif n3=="lower":
  member_name="identifi"
 elif n3=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 k7=member_name[:8];su=8-len(k7)
 magic=b"IWAD"if lO=="iwad"else j8;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 kK=[];dX=0;fI=0;kS=0;decoded=[];ok=True
 qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dX+=data_bits;fI+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oa.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 h6=sum(r["stored"]for r in kK);i8=0
 total_bytes=archive_block_bytes+h6+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(k7)*files,"nul_padding":8*
  su*files,"extra_entry":0,"data_bits":dX,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fI}
 total=sum(split.values());hT=dX
 gV=("magic","numlumps","infotableofs")
 k0=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gV)
  for k in gV:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k0)
  for k in k0:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0];archive_blocks=files+1
 field=k7.encode()+bytes(su);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kK:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kK:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fH=(magic+pl(files)+pl(dir_offset))
 assert len(fH)==12
 i4=(pl(offsets[0])+pl(first["stored"])+field)
 assert len(i4)==header_block;header_bytes=fH+i4
 header_vals=(magic.decode(),files,dir_offset,k7,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  k7),su,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pl(files)),tuple(pl(
  dir_offset)),tuple(pl(offsets[0])),tuple(pl(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(oa),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h6,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,su,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(k7),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  k7),su),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
en=b"KenSilverman"
def pd(value):
 return int(value).to_bytes(4,"little")
def pY(seq,n3="primary",q6="primary",container_mode=
 "primary",data_mode="wlit",k1=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="X.DAT"
 elif n3=="lower":
  member_name="identifi.dat"
 elif n3=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 k7=member_name[:12];su=12-len(k7)
 signature=b"kensilverman"if q6=="lower_sig"else en;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 kK=[];dX=0;fI=0;kS=0;decoded=[];ok=True
 qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dX+=data_bits;fI+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oa.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 h6=sum(r["stored"]for r in kK);i8=0
 total_bytes=archive_block_bytes+h6+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(k7)*files
  ,"nul_padding":8*su*files,"size":32*files,"extra_entry":0,
  "data_bits":dX,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fI}
 total=sum(split.values());hT=dX
 gV=("signature","numfiles");k0=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gV)
  for k in gV:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k0)
  for k in k0:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0];archive_blocks=files+1
 field=k7.encode()+bytes(su);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in kK:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in kK:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fH=(signature+pd(files));assert len(fH)==16
 i4=(field+pd(first["stored"]));assert len(i4)==header_block
 header_bytes=fH+i4
 header_vals=(signature.decode(),files,dir_offset,k7,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  k7),su,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pd(files)),tuple(pd(
  dir_offset)),tuple(field),tuple(pd(first["stored"])),tuple(
  pd(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(oa),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h6,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,su,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(k7),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  k7),su),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ep=b"DHF"
def pe(value):
 return int(value).to_bytes(4,"little")
def p2(seq,n3="primary",q6="primary",container_mode=
 "primary",data_mode="wlit",k1=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 size=k1
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n3=="short":
  member_name="X.DAT"
 elif n3=="lower":
  member_name="identifiers.d"
 elif n3=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 k7=member_name[:13];su=13-len(k7)
 signature=b"dhf"if q6=="lower_sig"else ep;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oa=[]
 kK=[];dX=0;fI=0;kS=0;decoded=[];ok=True
 qL=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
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
  kK.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dX+=data_bits;fI+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oa.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
   elements.append((len(elements)+1,ei,"literal",qL+t+1,1,(x,index[
    x]),charge,kS))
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
  qL+=m
 h6=sum(r["stored"]for r in kK);i8=0
 total_bytes=archive_block_bytes+h6+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(k7)*files
  ,"nul_padding":8*su*files,"size":32*files,"extra_entry":0,
  "data_bits":dX,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fI}
 total=sum(split.values());hT=dX
 gV=("signature","numfiles");k0=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gV)
  for k in gV:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k0)
  for k in k0:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kK[0];archive_blocks=files+1
 field=k7.encode()+bytes(su);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in kK:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in kK:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fH=(signature+pe(files));assert len(fH)==7
 i4=(field+pe(first["stored"]));assert len(i4)==header_block
 header_bytes=fH+i4
 header_vals=(signature.decode(),files,dir_offset,k7,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  k7),su,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pe(files)),tuple(pe(
  dir_offset)),tuple(field),tuple(pe(first["stored"])),tuple(
  pe(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(oa),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h6,"packed_bytes":h6,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dX,"rep_bits":
  fI,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h6,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,su,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(k7),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  k7),su),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ij=b"(This file must be converted with BinHex 4.0)"
fk=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fk)==64;assert len(ij)==45
def kh(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dD(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gB(data):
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
def ki(data,q1):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif q1 and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def p3(seq,iE="primary",line_mode="lf",wrap=64,n3=
 "primary",oE="primary",gb="empty",q0="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if n3=="short":
  member_name="X.DAT"
 elif n3=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oD="BINA"if oE=="bina_muse"else"TEXT"
 rK="MUSE"if oE=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qU=payload if gb=="copy"else b"";name_bytes=member_name.encode()
 lu=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oD.
  encode()+rK.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qU).to_bytes(4,"big"))
 lm=kh(lu);pI=kh(payload)
 hX=kh(qU);header=lu+lm.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pI.to_bytes(2,"big")+qU+hX.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=lu+payload+qU
 else:
  binary=(header+payload+pI.to_bytes(2,"big")+qU+hX
   .to_bytes(2,"big"))
 g6=len(binary)
 if q0=="run":
  rle,escaped=gB(binary)
 else:
  rle,escaped=dD(binary)
 on=len(rle);encoded_chars=(8*on+5)//6
 qI=encoded_chars*6-8*on
 acc=int.from_bytes(rle,"big")<<qI if on else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fk[(acc>>shift)&63])
 rU="".join(chars).encode();assert len(rU)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rU[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lC=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=ij
 if iE in("no_banner","banner_excluded"):
  iF=b"";iD=0;eT=0
 elif iE=="banner_no_lf":
  iF=banner;iD=8*len(banner);eT=0
 else:
  iF=banner+eol;iD=8*len(banner);eT=8*len(eol)
 if iE=="colons_lfs_excluded":
  text=banner+rU
  split={"banner":iD,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(iF+b":"+body+b":"+eol)
  split={"banner":iD,"banner_lf":eT,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lC,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if iE not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if iE=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif iE=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if iE!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rU:
   ok=False
  rev={c:i for i,c in enumerate(fk)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qI and value&((1<<qI)-1):
   ok=False
  qZ=(value>>qI).to_bytes(on,"big")if on else b""
  if qZ!=rle:
   ok=False
  iP=ki(qZ,q0=="run")
  if iP!=binary:
   ok=False
  if container_mode=="no_header":
   fork=iP[:data_bytes]if iP else b""
   rest=iP[data_bytes:]if iP else b""
   if len(rest)!=4+len(qU):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pI:
    ok=False
   elif rest[2:2+len(qU)]!=qU:
    ok=False
   elif int.from_bytes(rest[2+len(qU):],"big")!=hX:
    ok=False
  elif container_mode=="no_crcs":
   fork=iP[len(lu):len(lu)+data_bytes]if iP else b""
   if iP[:len(lu)]!=lu:
    ok=False
  else:
   if iP[:len(header)]!=header:
    ok=False
   fork=iP[len(header):len(header)+data_bytes]if iP else b""
   tail=iP[len(header)+data_bytes:]if iP else b""
   if len(tail)!=4+len(qU):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pI:
    ok=False
   elif tail[2:2+len(qU)]!=qU:
    ok=False
   elif int.from_bytes(tail[2+len(qU):],"big")!=hX:
    ok=False
   if kh(lu)!=lm:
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
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(ij.decode(),member_name,0,oD,rK,0,
  data_bytes,len(qU),lm,pI,hX,g6,
  on,escaped,encoded_chars,lC,qI,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oD.encode()),tuple(rK.
  encode()),tuple(lm.to_bytes(2,"big")),tuple(pI.to_bytes(2
  ,"big")),tuple(hX.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qU)),("encoded_chars",encoded_chars),("lines"
  ,lC))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":oa,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*on,"packed_bytes":on,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":jm,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":g6,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":g6,"archive_pad_bytes":qI,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(lm,pI,
  hX,escaped),"trailer_hex":(tuple(lm.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(ij.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lC,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rU}
def cx(data,oP):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oP=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cw(chars,oP):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oP=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rk(seq,ob="644",n3="primary",line_mode="lf",
 oP="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if n3=="short":
  member_name="X.DAT"
 elif n3=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=ob;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jo=f"begin {perm} {member_name}";jn=jo.encode()+eol
 oO=b"`"if oP=="backtick"else b" ";zero_line=oO+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lY=len(chunks);fL=[];nt=0;space_count=0;kU=[]
 for chunk in chunks:
  enc,pad,spaces=cx(chunk,oP);nt+=pad
  space_count+=spaces;fL.append(enc)
  if container_mode=="length_excluded":
   kU.append(enc)
  else:
   kU.append(bytes([32+len(chunk)])+enc)
 rU=b"".join(fL);encoded_chars=len(rU)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qy=container_mode in("no_header_end","header_end_excluded")
 lg=b""if qy else jn;li=b""if qy else end_line
 body=b"".join(line+eol for line in kU)
 text=lg+body+zero_line+li
 split={"header":0 if qy else 8*len(jo),"header_lf":0 if
  qy else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lY,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lY,"zero_line":8*len(zero_line),
  "end_line":0 if qy else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hS=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oO:
    length=raw[0]-32;rT=4*((length+2)//3)
    kI=cw(raw[1:1+rT],oP)
    if kI is None or length<1:
     ok=False
     break
    parts.append(kI[:length]);raw=raw[1+rT:]
   if raw!=oO:
    ok=False
   hS=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oO:
    ok=False;dW=lines
   else:
    dW=lines[:-1]
   if len(dW)!=lY:
    ok=False
   parts=[]
   for line in dW:
    if container_mode=="length_excluded":
     kI=cw(line,oP)
     if kI is None:
      ok=False;kI=b""
     parts.append(kI)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kI=cw(line[1:],oP)
     if kI is None:
      ok=False;kI=b""
     parts.append(kI[:length])
   hS=b"".join(parts)
   if container_mode=="length_excluded":
    hS=hS[:data_bytes]
  if hS!=payload:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"uue",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,int(perm),oP,chunk_size,
  data_bytes,lY,len(jn),encoded_chars,nt,byte_pad
  ,len(text),lY,lY,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jo.encode()),tuple(oO),tuple(b"end"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("chunks",
  lY),("encoded_chars",encoded_chars),("length_chars",lY)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oa,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nt,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nt,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nt,"archive_pad_bytes":nt,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lY,encoded_chars,nt,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"crc32":0,
  "archive_block_bytes":len(jn)+len(zero_line)+len(end_line),
  "dir_offset":len(jn),"dir_length":lY,"offsets":(len(
  jn),),"header_bytes":jn,"uue_text":text,"uue_data":
  payload,"uue_encoded":rU}
go=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cz(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];j0=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    j0+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(go[group])
 return bytes(out),pad,j0
def cy(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in go:
    group=go.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rn(seq,ob="644",n3="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if n3=="short":
  member_name="X.DAT"
 elif n3=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=ob;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jo=f"begin {perm} {member_name}";jn=jo.encode()+eol
 oO=b" "if alphabet_mode=="uue"else b"+";zero_line=oO+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lY=len(chunks);fL=[];nt=0;zero_count=0;kU=[]
 for chunk in chunks:
  enc,pad,zeros=cz(chunk,alphabet_mode);nt+=pad
  zero_count+=zeros;fL.append(enc)
  if container_mode=="length_excluded":
   kU.append(enc)
  else:
   if alphabet_mode=="uue":
    jt=bytes([32+len(chunk)])
   else:
    jt=go[len(chunk):len(chunk)+1]
   kU.append(jt+enc)
 rU=b"".join(fL);encoded_chars=len(rU)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qy=container_mode in("no_header_end","header_end_excluded")
 lg=b""if qy else jn;li=b""if qy else end_line
 body=b"".join(line+eol for line in kU)
 text=lg+body+zero_line+li
 split={"header":0 if qy else 8*len(jo),"header_lf":0 if
  qy else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lY,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lY,"zero_line":8*len(zero_line),
  "end_line":0 if qy else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hS=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oO:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in go:
     length=go.index(raw[0])
    else:
     length= -1
    rT=4*((length+2)//3)
    kI=cy(raw[1:1+rT],alphabet_mode)
    if kI is None or length<1:
     ok=False
     break
    parts.append(kI[:length]);raw=raw[1+rT:]
   if raw!=oO:
    ok=False
   hS=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oO:
    ok=False;dW=lines
   else:
    dW=lines[:-1]
   if len(dW)!=lY:
    ok=False
   parts=[]
   for line in dW:
    if container_mode=="length_excluded":
     kI=cy(line,alphabet_mode)
     if kI is None:
      ok=False;kI=b""
     parts.append(kI)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in go:
      length=go.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kI=cy(line[1:],alphabet_mode)
     if kI is None:
      ok=False;kI=b""
     parts.append(kI[:length])
   hS=b"".join(parts)
   if container_mode=="length_excluded":
    hS=hS[:data_bytes]
  if hS!=payload:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"xxe",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lY,len(jn),encoded_chars,nt,byte_pad
  ,len(text),lY,lY,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jo.encode()),tuple(oO),tuple(b"end"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("chunks",
  lY),("encoded_chars",encoded_chars),("length_chars",lY)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oa,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nt,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nt,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nt,"archive_pad_bytes":nt,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lY,encoded_chars,nt,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"crc32":0,
  "archive_block_bytes":len(jn)+len(zero_line)+len(end_line),
  "dir_offset":len(jn),"dir_length":lY,"offsets":(len(
  jn),),"header_bytes":jn,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rU,"xxe_alphabet":go}
def gU(payload,line_size,i6,container_mode):
 pE={0,10,13,61}
 if i6=="tab":
  pE=pE|{9}
 emitted=bytearray();oG=0;rY=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pr=len(emitted)%line_size==0
  lD=(pr and c in(32,46)and i6!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);oG+=1
  elif c in pE or lD:
   emitted.append(61);emitted.append((c+64)%256);rY+=1
   if lD and c not in pE:
    line_start_escapes+=1
  else:
   emitted.append(c);oG+=1
 return(bytes(emitted),oG,rY,line_start_escapes)
def bI(emitted,container_mode):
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
def oM(seq,line_size=128,n3="primary",line_mode="crlf",
 i6="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gK(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mV(v))if v else 0
 if n3=="short":
  member_name="X.DAT"
 elif n3=="lower":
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
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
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
  jo=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jo=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jh=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jh+=f" pcrc32={crc32:08x}"
 jn=jo.encode()+eol;jg=jh.encode()+eol
 emitted,oG,rY,line_start_escapes=gU(payload,
  line_size,i6,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"unescaped_bytes":8*oG,
  "escape_introducers":8*(rY-line_start_escapes),"escaped_bytes":8*(
  rY-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*n5,"footer":0 if qy else 8
  *len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   if f"size={data_bytes}"not in jo:
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   if f"crc32={crc32:08x}"not in jh:
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oj=len(emitted)
   while oj>0:
    take=min(line_size,oj);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oj-=take
   if pos!=len(raw):
    ok=False
   hs=b"".join(parts)
  elif not eol:
   hs=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   hs=b"".join(rows)
  if hs!=emitted:
   ok=False
  hS=bI(hs,container_mode)
  if hS is None:
   ok=False;hS=b""
  if hS!=payload:
   ok=False
  if binascii.crc32(hS)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"yenc",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,i6,line_size,
  data_bytes,n5,len(jn),len(emitted),rY,byte_pad,len
  (text),oG,n5,len(emitted),len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("emitted_bytes",len(emitted)),("escape_count",rY),(
  "text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rY,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rY,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rY,"archive_pad_bytes":rY,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(emitted),rY,
  line_start_escapes),"trailer_hex":(tuple(jg),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jn),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jn),
  "main_block":len(jn),"file_block":len(jn),"crc32":
  crc32,"archive_block_bytes":len(jn)+len(jg),
  "dir_offset":len(jn),"dir_length":n5,"offsets":(len(
  jn),),"header_bytes":jn,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oZ=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
o0=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def ez(payload,alphabet_mode,hR,container_mode):
 alphabet=o0 if alphabet_mode=="urlsafe"else oZ;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kT=len(chars);l5=(-kT)%4
 if hR=="none"or container_mode=="padding_excluded":
  n7=0
 else:
  n7=l5
 rU=("".join(chars)+"="*n7).encode()
 return rU,kT,n7
def bk(rU,alphabet_mode):
 alphabet=o0 if alphabet_mode=="urlsafe"else oZ
 try:
  text=rU.decode("ascii")
 except Exception:
  return None
 q8=text.rstrip("=");n7=len(text)-len(q8)
 if n7>2 or"="in q8:
  return None
 if n7 and len(text)%4:
  return None
 if len(q8)%4==1:
  return None
 if any(c not in alphabet for c in q8):
  return None
 padded=q8+"="*((-len(q8))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iL(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,n7=ez(payload,alphabet_mode,
  hR,container_mode)
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"encoded_data_chars":8*kT,
  "padding_chars":8*n7,"encoded_line_crlfs":8*len(eol)*n5,
  "footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=bk(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"base64",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,len(rU),len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("padding_count",n7),(
  "text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"base64_text":text,"base64_data":payload,"base64_encoded":
  rU}
oX=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oV=("0123456789ABCDEFGHIJKLMNOPQRSTUV");mD={0:0,1:2,2:4,3:5,4:7,5:8}
oW={0:0,2:6,4:4,5:3,7:1}
def ev(payload,alphabet_mode,hR,container_mode):
 alphabet=oV if alphabet_mode=="hex"else oX;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mD[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kT=len(chars);l5=(-kT)%8
 if hR=="none"or container_mode=="padding_excluded":
  n7=0
 else:
  n7=l5
 rU=("".join(chars)+"="*n7).encode()
 return rU,kT,n7
def bf(rU,alphabet_mode):
 alphabet=oV if alphabet_mode=="hex"else oX
 try:
  text=rU.decode("ascii").upper()
 except Exception:
  return None
 q8=text.rstrip("=");n7=len(text)-len(q8)
 if"="in q8:
  return None
 rem=len(q8)%8
 if rem not in oW:
  return None
 if n7 and(len(text)%8 or n7!=oW[rem]):
  return None
 if any(c not in alphabet for c in q8):
  return None
 padded=q8+"="*((-len(q8))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iH(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,n7=ev(payload,alphabet_mode,
  hR,container_mode)
 if label_mode=="lower_encoded":
  rU=rU.lower()
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"encoded_data_chars":8*kT,
  "padding_chars":8*n7,"encoded_line_crlfs":8*len(eol)*n5,
  "footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=bf(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"base32",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,len(rU),len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("padding_count",n7),(
  "text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"base32_text":text,"base32_data":payload,"base32_encoded":
  rU}
_B16="0123456789ABCDEF";j2="0123456789abcdef"
def eu(payload,alphabet_mode,hR,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rU="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rU=" ".join(pairs)
 elif alphabet_mode=="colon":
  rU=":".join(pairs)
 elif alphabet_mode=="0x":
  rU="".join("0x"+p for p in pairs)
 else:
  rU="".join(pairs)
 raw=rU.encode()
 return raw,len(raw),0
def be(rU,alphabet_mode):
 try:
  text=rU.decode("ascii")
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
 alphabet=j2 if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def iG(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,n7=eu(payload,alphabet_mode,
  hR,container_mode)
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"encoded_data_chars":8*kT,
  "padding_chars":8*n7,"encoded_line_crlfs":8*len(eol)*n5,
  "footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=be(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"base16",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,len(rU),len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("padding_count",n7),(
  "text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"base16_text":text,"base16_data":payload,"base16_encoded":
  rU}
def eB(payload,alphabet_mode):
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
def eA(payload,alphabet_mode,hR,container_mode):
 groups=eB(payload,alphabet_mode)
 if alphabet_mode=="space":
  rU=b" ".join(groups)
 else:
  rU=b"".join(groups)
 return rU,len(rU),0
def bl(rU,alphabet_mode):
 try:
  text=rU.decode("ascii")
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
   if eB(raw,"primary")[0].decode()!=group:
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
def iM(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jo="<~";jh="~>"
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,n7=eA(payload,alphabet_mode,
  hR,container_mode)
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"encoded_data_chars":8*kT,
  "padding_chars":8*n7,"encoded_line_crlfs":8*len(eol)*n5,
  "footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=bl(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"base85",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,len(rU),len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("padding_count",n7),(
  "text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"base85_text":text,"base85_data":payload,"base85_encoded":
  rU}
oY=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
ih=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
ii=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cS(alphabet_mode):
 if alphabet_mode=="flickr":
  return ih
 if alphabet_mode=="ripple":
  return ii
 return oY
def ex(payload,alphabet_mode,hR,container_mode):
 alpha=cS(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jS="".join(reversed(digits));rU=alpha[0]*zeros+jS
 if alphabet_mode=="space":
  groups=[rU[i:i+8]for i in range(0,len(rU),8)];rU=" ".join(groups)
 raw=rU.encode()
 return raw,len(raw)-zeros,zeros
def bh(rU,alphabet_mode):
 try:
  text=rU.decode("ascii")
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
 alpha=cS(alphabet_mode)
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
def iJ(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,n7=ex(payload,alphabet_mode,
  hR,container_mode)
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"encoded_data_chars":8*kT,
  "padding_chars":8*n7,"encoded_line_crlfs":8*len(eol)*n5,
  "footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=bh(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"base58",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,len(rU),len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("padding_count",n7),(
  "text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"base58_text":text,"base58_data":payload,"base58_encoded":
  rU}
gq=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
j5=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
j4=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cT(alphabet_mode):
 if alphabet_mode=="upper":
  return j5
 if alphabet_mode=="lower":
  return j4
 return gq
def ey(payload,alphabet_mode,hR,container_mode):
 alpha=cT(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jS="".join(reversed(digits));rU=alpha[0]*zeros+jS
 if alphabet_mode=="space":
  groups=[rU[i:i+8]for i in range(0,len(rU),8)];rU=" ".join(groups)
 raw=rU.encode()
 return raw,len(raw)-zeros,zeros
def bj(rU,alphabet_mode):
 try:
  text=rU.decode("ascii")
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
 alpha=cT(alphabet_mode)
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
def iK(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,n7=ey(payload,alphabet_mode,
  hR,container_mode)
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"encoded_data_chars":8*kT,
  "padding_chars":8*n7,"encoded_line_crlfs":8*len(eol)*n5,
  "footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=bj(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"base62",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,len(rU),len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("padding_count",n7),(
  "text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"base62_text":text,"base62_data":payload,"base62_encoded":
  rU}
j3=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def ew(payload,alphabet_mode,hR,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(j3[d]for d in digits);i+=2
 lj=len(chars);h3=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(j3[d]for d in digits);h3=2
 rU="".join(chars)
 if alphabet_mode=="space":
  groups=[rU[j:j+8]for j in range(0,len(rU),8)];rU=" ".join(groups)
  if groups:
   lj+=len(groups)-1
 raw=rU.encode()
 return raw,lj,h3
def bg(rU,alphabet_mode):
 try:
  text=rU.decode("ascii")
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
 if any(c not in j3 for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[j3.index(c)for c in text];raw=bytearray()
 pX=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pX,3):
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
def iI(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,n7=ew(payload,alphabet_mode,
  hR,container_mode)
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"full_pair_chars":8*kT,
  "final_single_byte_chars":8*n7,"encoded_line_crlfs":8*len(eol)*
  n5,"footer":0 if qy else 8*len(jh),"footer_crlf":
  0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=bg(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"base45",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,rU.count(b" "),len(jg),len
  (jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("final_single_byte_chars",
  n7),("space_chars",rU.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"base45_text":text,"space_chars":rU.count(b" "),
  "base45_data":payload,"base45_encoded":rU}
j9=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def iA(payload,alphabet_mode,hR,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 n7=(-len(data))%4;padded=data+bytes(n7);chars=[]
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
  chars.extend(j9[d]for d in digits)
 rU="".join(chars)
 if alphabet_mode=="space":
  groups=[rU[j:j+8]for j in range(0,len(rU),8)];rU=" ".join(groups)
 raw=rU.encode()
 return raw,len(raw),n7
def bS(rU,alphabet_mode):
 try:
  text=rU.decode("ascii")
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
 if any(c not in j9 for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[j9.index(c)for c in text];raw=bytearray()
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
def rp(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,n7=iA(payload,alphabet_mode,
  hR,container_mode)
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"encoded_chars":8*kT,
  "encoded_line_crlfs":8*len(eol)*n5,"footer":0 if qy else 8
  *len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=bS(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)<k2:
   ok=False
  if any(hS[k2:]):
   ok=False
  hS=hS[:k2]
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"z85",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,rU.count(b" "),len(jg),len
  (jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("zero_pad_bytes",n7),
  ("space_chars",rU.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"z85_text":text,"space_chars":rU.count(b" "),
  "z85_data":payload,"z85_encoded":rU}
fi=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fm(mode):
 if mode=="rev_alpha":
  return fi[::-1]
 return fi
def bZ(data,mode):
 alpha=fm(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eC(payload,alphabet_mode,hR,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rU,stats=bZ(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rU[j:j+8]for j in range(0,len(rU),8)];rU=" ".join(groups)
 raw=rU.encode()
 return raw,len(raw),stats
def bm(rU,alphabet_mode):
 try:
  text=rU.decode("ascii")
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
 alpha=fm(alphabet_mode)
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
def iN(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats=eC(payload,alphabet_mode,
  hR,container_mode)
 (rD,rE,pair_count,final_n,final_b,n7)=stats
 if line_size:
  lines=[rU[i:i+line_size]for i in range(0,len(rU),line_size)]
 else:
  lines=[rU]if rU else[]
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=b"".join(line+eol for line in lines)
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"encoded_chars":8*kT,
  "encoded_line_crlfs":8*len(eol)*n5,"footer":0 if qy else 8
  *len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  if not eol:
   ht=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n5:
    ok=False
   ht=b"".join(rows)
  if ht!=rU:
   ok=False
  hS=bm(ht,alphabet_mode)
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"base91",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),len(rU),n7,byte_pad,
  len(text),kT,n5,rU.count(b" "),len(jg),len
  (jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",len(rU)),("final_flush_chars",
  n7),("space_chars",rU.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rD),("chunk14_count",rE),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,len(rU),n7,kT)
  ,"trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"base91_text":text,"space_chars":rU.count(b" "),
  "base91_data":payload,"base91_encoded":rU}
def iw(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=iw(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mJ(data,i,cur,limit,mode):
 b=data[i];ln=iw(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def eL(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mJ(data,i,len(cur),limit,mode)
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
def kp(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eL(data,alphabet_mode,line_size,eol)
def dH(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nI):
   return None
  pB=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rI=row[:-1]
   else:
    rI=row
   if rI[-1:]in(b" ",b"\t"):
    return None
   pB.append(rI)
 else:
  pB=[];pos=0
  for j,ln in enumerate(nI):
   rI=body[pos:pos+ln]
   if len(rI)!=ln:
    return None
   pos+=ln
   if j<len(nI)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rI[-1:]in(b" ",b"\t"):
    return None
   pB.append(rI)
  if pos!=len(body):
   return None
 if[len(c)for c in pB]!=nI:
  return None
 text=b"".join(pB)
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
 back=bytes(out);again,_c,_s,_l=eL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sF(seq,line_size=76,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=kp(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"literal_chars":8*nK,"escaped_triplets"
  :24*nn,"literal_space_tab":8*jv,"escaped_space_tab":24*
  i7,"soft_breaks":8*n7,"soft_break_crlfs":8*len(eol)*
  n7,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qy
  else 8*len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=dH(ht,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"qp",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("soft_breaks",n7),(
  "literal_space_tab",jv),("text_bytes",len(text)),(
  "literal_count",nK),("escaped_count",nn),(
  "escaped_space_tab",i7),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"qp_text":text,"space_chars":jv,"qp_data":payload,
  "qp_encoded":rU}
j7=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
o1=set(b"!$&'()*+,;=")
def gF(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in j7:
  return True
 if mode=="subdelims"and byte in o1:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def ko(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gF(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dG(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=ko(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 n7=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],n7,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def iv(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dG(data,alphabet_mode,line_size,eol)
def c4(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nI):
   return None
  pB=rows
 else:
  pB=[];pos=0
  for ln in nI:
   rI=body[pos:pos+ln]
   if len(rI)!=ln:
    return None
   pos+=ln;pB.append(rI)
  if pos!=len(body):
   return None
 if[len(c)for c in pB]!=nI:
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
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
  elif gF(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dG(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qK(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=iv(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"literal_chars":8*nK,"percent_triplets"
  :24*nn,"line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qy else 8*len(jh),
  "footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=c4(ht,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1)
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"pct",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "space_count",jv),("text_bytes",len(text)),("literal_count",
  nK),("escaped_count",nn),("plus_count",i7),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"pct_text":text,"space_chars":jv,"pct_data":
  payload,"pct_encoded":rU}
def gI(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gH(data,mode):
 offset=gI(mode)
 return"".join(chr(offset+byte)for byte in data)
def eK(data,mode):
 mapped=gH(data,mode)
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
def c5(data,mode,line_size,eol):
 raw=eK(data,mode);mapped=gH(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qA=len(mapped)-basic
 r6=raw.count(b"-");hv=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qA,r6,hv,n7,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c5(data,alphabet_mode,line_size,eol)
def cn(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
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
 offset=gI(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=c5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def od(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=gG(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"punycode_body_chars":8*(kT-
  jv),"delimiter_hyphens":8*jv,"line_crlfs":8*len(eol)*
  n7,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qy
  else 8*len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=cn(ht,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"puny",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "delimiter_hyphens",jv),("text_bytes",len(text)),(
  "basic_count",nK),("nonbasic_count",nn),(
  "first_hyphen_pos",i7),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"puny_text":text,"hyphen_chars":jv,"puny_data":
  payload,"puny_encoded":rU}
def gT(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gS(data,mode):
 offset=gT(mode)
 return"".join(chr(offset+byte)for byte in data)
rv=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gP(ch,mode):
 if mode=="optional":
  return ch in rv
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gR(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rv:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rv and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def eQ(data,mode):
 mapped=gS(data,mode)
 if mode=="optional":
  return gR(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def ku(raw,mode):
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
def dc(data,mode,line_size,eol):
 raw=eQ(data,mode);mapped=gS(data,mode)
 direct=sum(1 for ch in mapped if gP(ch,mode));sU=len(mapped)-direct
 starts,terms=ku(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sU,len(starts),starts[0]if starts else-1,n7,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dc(data,alphabet_mode,line_size,eol)
def cv(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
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
 offset=gT(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dc(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oH(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=gQ(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"utf7_body_chars":8*(kT-jv-
  mk),"shift_starts":8*jv,"shift_terminators":8*
  mk,"line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qy else 8*len(jh),
  "footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=cv(ht,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"utf7",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "shift_starts",jv),("text_bytes",len(text)),("direct_count",
  nK),("shifted_count",nn),("first_shift_pos",i7),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mk),("shift_start_positions",ov),(
  "shift_terminator_positions",rf))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"utf7_text":text,"shift_chars":jv,"utf7_data":
  payload,"utf7_encoded":rU}
def gO(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gN(byte,mode):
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
def eP(data,mode):
 return"".join(gN(byte,mode)for byte in data).encode("ascii")
def kt(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;ny=0;i=0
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
    ny+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 mP=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-mP-u_count-ny
 return(mP,u_count,esc,first,ny,tuple(dist),other)
def db(data,mode,line_size,eol):
 raw=eP(data,mode)
 (mP,u_count,esc,first,ny,dist,other)=kt(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mP,u_count,esc,first,n7,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ny,
  dist,other)
 return body,encoded_chars,stats,lines
def gM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return db(data,alphabet_mode,line_size,eol)
def cu(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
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
 back=bytes(out);again,_c,_s,_l=db(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oF(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=gM(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"backslash_chars":8*nK,"u_chars":8*
  nn,"hex_digit_chars":8*mk,"other_body_chars":8*rf,
  "line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=cu(ht,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"uesc",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("backslash_count"
  ,nK),("u_count",nn),("first_escape_pos",i7),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mk),("hex_digit_distribution",ov),(
  "other_body_chars",rf))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"uesc_text":text,"escape_chars":jv,"uesc_data":
  payload,"uesc_encoded":rU}
def gz(byte,mode):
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
def eH(data,mode):
 return"".join(gz(byte,mode)for byte in data).encode("ascii")
def ft(mode):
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
def kg(raw,mode):
 dist=[0]*16;ent=0;first= -1;ny=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=ft(mode);i=0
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
     ny+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-ny-semi
 return(amp,hash_count,ent,first,ny,tuple(dist),other,x_count,semi
  )
def cY(data,mode,line_size,eol):
 raw=eH(data,mode)
 (amp,hash_count,ent,first,ny,dist,other,x_count,semi)=kg(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,n7,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ny,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gy(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cY(data,alphabet_mode,line_size,eol)
def cl(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ft(mode)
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
 back=bytes(out);again,_c,_s,_l=cY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nx(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=gy(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,x_count,
  mc)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"ampersand_chars":8*nK,"hash_chars":8*
  nn,"x_chars":8*x_count,"hex_digit_chars":8*mk,
  "semicolon_chars":8*mc,"other_body_chars":8*rf,
  "line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=cl(ht,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"hent",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "entity_count",jv),("text_bytes",len(text)),("ampersand_count"
  ,nK),("hash_count",nn),("first_entity_pos",i7),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mk),("hex_digit_distribution",ov),(
  "other_body_chars",rf),("x_count",x_count),("semicolon_count",
  mc),("body_chars",kT))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"hent_text":text,"entity_chars":jv,"hent_data":
  payload,"hent_encoded":rU}
def ip(byte,mode):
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
def fn(data,mode):
 return"".join(ip(byte,mode)for byte in data).encode("ascii")
def gx(mode):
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
def mF(raw,mode):
 dist=[0]*16;ent=0;first= -1;ny=0;mP=0;sc=0;space=0
 pat=gx(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mP+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));sc+=lead
   for c in digits:
    ny+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mP-ny-space
 return(mP,sc,ent,first,ny,tuple(dist),other,space,
  ny-sc)
def dy(data,mode,line_size,eol):
 raw=fn(data,mode)
 (mP,sc,ent,first,ny,dist,other,space,qV)=mF(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mP,sc,ent,first,n7,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ny,
  dist,other,space,qV)
 return body,encoded_chars,stats,lines
def io(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dy(data,alphabet_mode,line_size,eol)
def cV(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gx(mode)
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
 back=bytes(out);again,_c,_s,_l=dy(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pF(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=io(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,x_count,
  mc)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"backslash_chars":8*nK,
  "leading_zero_hex_digit_chars":8*nn,"other_hex_digit_chars":8*
  mc,"space_chars":8*x_count,"other_body_chars":8*rf,
  "line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=cV(ht,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"css",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("backslash_count"
  ,nK),("leading_zero_hex_digit_count",nn),(
  "first_escape_pos",i7),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mk),(
  "hex_digit_distribution",ov),("other_body_chars",rf),(
  "space_count",x_count),("other_hex_digit_count",mc),(
  "body_chars",kT))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"css_text":text,"escape_chars":jv,"css_data":
  payload,"css_encoded":rU}
def kl(byte,mode):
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
def gC(data,mode):
 return"".join(kl(byte,mode)for byte in data).encode("ascii")
def it(mode):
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
def pf(raw,mode):
 dist=[0]*16;ent=0;first= -1;ny=0;mP=0;u_count=0;brace=0;np=0
 pat=it(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mP+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    np+=1
   for c in digits:
    ny+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mP-u_count-brace-ny
 return(mP,u_count,ent,first,ny,tuple(dist),other,brace,
  np)
def eI(data,mode,line_size,eol):
 raw=gC(data,mode)
 (mP,u_count,ent,first,ny,dist,other,brace,np)=pf(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mP,u_count,ent,first,n7,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ny,
  dist,other,brace,np)
 return body,encoded_chars,stats,lines
def kj(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eI(data,alphabet_mode,line_size,eol)
def dE(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=it(mode)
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
 back=bytes(out);again,_c,_s,_l=eI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def r9(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=kj(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,x_count,
  mc)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"backslash_chars":8*nK,"u_chars":8*
  nn,"brace_chars":8*x_count,"hex_digit_chars":8*mk,
  "other_body_chars":8*rf,"line_crlfs":8*len(eol)*n7,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qy else 8*
  len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=dE(ht,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"js",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("backslash_count"
  ,nK),("u_count",nn),("first_escape_pos",i7),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mk),("hex_digit_distribution",ov),(
  "other_body_chars",rf),("brace_count",x_count),(
  "first_hex_digit_one_count",mc),("body_chars",kT))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"js_text":text,"escape_chars":jv,"js_data":payload
  ,"js_encoded":rU}
def fA(byte,mode):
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
def dN(data,mode):
 return"".join(fA(byte,mode)for byte in data).encode("ascii")
def eN(mode):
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
def ix(raw,mode):
 dist=[0]*16;ent=0;first= -1;ny=0;mP=0;x_count=0;brace=0;np=0
 pat=eN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mP+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    np+=1
   for c in digits:
    ny+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mP-x_count-brace-ny
 return(mP,x_count,ent,first,ny,tuple(dist),other,brace,
  np)
def cq(data,mode,line_size,eol):
 raw=dN(data,mode)
 (mP,x_count,ent,first,ny,dist,other,brace,np)=ix(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mP,x_count,ent,first,n7,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ny,
  dist,other,brace,np)
 return body,encoded_chars,stats,lines
def fz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cq(data,alphabet_mode,line_size,eol)
def b8(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eN(mode)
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
 back=bytes(out);again,_c,_s,_l=cq(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def l9(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=fz(payload,alphabet_mode,
  line_size,eol)
 (nK,nn,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,x_count,
  mc)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"backslash_chars":8*nK,"x_chars":8*
  nn,"brace_chars":8*x_count,"hex_digit_chars":8*mk,
  "other_body_chars":8*rf,"line_crlfs":8*len(eol)*n7,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qy else 8*
  len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=b8(ht,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"regex",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("backslash_count"
  ,nK),("x_count",nn),("first_escape_pos",i7),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mk),("hex_digit_distribution",ov),(
  "other_body_chars",rf),("brace_count",x_count),(
  "first_hex_digit_one_count",mc),("body_chars",kT))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"regex_text":text,"escape_chars":jv,"regex_data":
  payload,"regex_encoded":rU}
eq={}
def rt(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gp(packed_bytes,n,coder="lzma2",n3="identifiers",bcj
 =False,i9=False,files=1,folders=None,fU=None,
 hw=None):
 if folders is None:
  folders=1;fU=[packed_bytes];hw=[n]
 pack=(1+rt(0)+rt(folders)+1+sum(rt(x)for x in
  fU)+1+1+4*folders+1)
 if coder=="lzma1":
  hf=1+3+rt(5)+5
 elif coder=="copy":
  hf=1+1
 else:
  hf=1+1+rt(1)+1
 if bcj:
  hf+=1+4
 unpack=(1+1+rt(folders)+1+folders*(rt(2 if bcj else 1)+
  hf)+1+sum(rt(x)for x in hw)+(rt(n)if bcj
  else 0)+1+1+4*folders+1)
 if n3=="none":
  name_prop=0;name_bytes=0
 elif n3=="x":
  name_bytes=4;name_prop=1+rt(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rt(1+24*files)+1+24*files
 k9=(1+rt(files)+name_prop+(32 if i9 else 0)+1)
 total=1+1+pack+unpack+1+k9+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":k9,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jP(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jW=False,qS=4,coder="lzma2",
 container_mode="primary",n3="identifiers",solid=None,bcj=False,
 i9=False):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 wlit=max(1,mV(v))if v else 0
 ng=chunk_size if coder=="lzma2"else max(1,n)
 kL=[seq[i:i+ng]for i in range(0,n,ng)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dr=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;d7=0;hQ=0
 packed_bits=0;kS=0;decoded=[];ok=True;fU=[]
 for ci,chunk in enumerate(kL):
  base=ci*ng;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;jm=0;counts["uncompressed_chunk"]+=1
   kS+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kS))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hQ+=pad;packed_bits+=payload+pad
   fU.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,jm,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=kn(chunk,i,window,max_len,overlap,jW)
   hr=ell<min_match
   if lazy and not hr and i+1<m:
    pP,_dn=kn(chunk,i+1,window,max_len,overlap,jW)
    if pP>=ell+1:
     hr=True
   if hr:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qS>0 else[];tokens=[];mm=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qa=mV(ell)
    if qS>0 and arg in ring:
     slot=ring.index(arg);charge=4+qa;tkind="rep_match"
    else:
     slot= -1;charge=20+qa;tkind="explicit_match"
    if qS>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qS:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mm+=charge
  if coder=="lzma1":
   choice="lzma";jm=0;payload=mm+32;pad=(-payload)%8;sR=0
   reset="lzma1"
  else:
   hI=mm+32;qm=(-hI)%8;fg=m*wlit
   mp=(-fg)%8
   if 48+hI+qm<=24+fg+mp:
    choice="lzma"
   else:
    choice="uncompressed"
   sR=(24+fg+mp-(48+hI+qm))
   if choice=="lzma":
    jm=48;payload=hI;pad=qm;reset="dict+state+props"
   else:
    jm=24;payload=fg;pad=mp;reset="uncompressed"
    sR= -sR
  chunk_headers+=jm;hQ+=pad;packed_bits+=jm+payload+pad
  fU.append((jm+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jm,payload,pad,sR))
  if choice=="lzma":
   dr+=mm;d7+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    kS+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kS))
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
   uncomp_bits+=payload;kS+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kS))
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
 if solid=="nonsolid"and len(kL)>1:
  end_control=8*len(kL)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gp(packed_bytes,n,coder=coder,n3=n3,bcj=
   bcj,i9=i9,files=files,folders=len(kL)or 1,
   fU=fU or[0],hw=[len(c)for c in
   kL]or[0])
 else:
  meta=gp(packed_bytes,n,coder=coder,n3=n3,bcj=
   bcj,i9=i9,files=files)
 signature=256;f4=8*meta["bytes"]
 if container_mode=="encoded_header":
  r3=meta["bytes"];fX=24+8*r3+8
  enc=gp(fX//8,r3);nj=1+enc["pack"]+enc["unpack"]+1
  f4=8*nj+fX
  meta=dict(meta,bytes=nj,encoded_header_packed=fX)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  f4=0
 elif container_mode=="no_container":
  signature=0;f4=0
 gi=dr+uncomp_bits
 split={"signature":signature,"metadata":f4,"chunk_headers":
  chunk_headers,"tokens":gi,"end_marker":d7,
  "padding":hQ,"end_control":end_control}
 total=sum(split.values());payload=gi+d7;header=total-payload
 fixed=total-gi
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kL),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eq={}
def fC(byte,mode):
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
def dO(data,mode):
 return"".join(fC(byte,mode)for byte in data).encode("ascii")
def eO(mode):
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
def iy(raw,mode):
 dist=[0]*16;ent=0;first= -1;ny=0;dollar=0;quote=0;mP=0;u_count=0
 zero=0;one=0;pat=eO(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mP+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    ny+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mP-u_count-zero-one-ny
 return(dollar,quote,mP,u_count,zero,one,ent,first,ny,tuple
  (dist),other)
def cr(data,mode,line_size,eol):
 raw=dO(data,mode)
 (dollar,quote,mP,u_count,zero,one,ent,first,ny,dist,other)\
  =iy(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mP,u_count,zero,one,ent,first,n7,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,ny,dist,other)
 return body,encoded_chars,stats,lines
def fB(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cr(data,alphabet_mode,line_size,eol)
def b9(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eO(mode)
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
 back=bytes(out);again,_c,_s,_l=cr(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def me(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=fB(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nK,u_count,zero_count,one_count,
  jv,i7,n7,ke,max_line_len,mean_line_len
  ,mk,ov,rf)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nK,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mk,"other_body_chars":8*rf,"line_crlfs":8*len(eol)*
  n7,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qy
  else 8*len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=b9(ht,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"shell",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nK)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",i7),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mk),(
  "hex_digit_distribution",ov),("other_body_chars",rf),(
  "body_chars",kT))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"shell_text":text,"escape_chars":jv,"shell_data":
  payload,"shell_encoded":rU}
gs=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fx(byte,mode):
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
def dF(data,mode):
 return"".join(fx(byte,mode)for byte in data).encode("ascii")
def eJ(mode):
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
def iu(raw,mode):
 l3=mode in gs;dist=[0]*(8 if l3 else 16);ent=0;first= -1
 dollar=0;quote=0;mP=0;u_count=0;x_count=0;jA=0;ny=0
 pat=eJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mP+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if l3:
    jA+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ny+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mP-u_count-x_count-jA-ny
 return(dollar,quote,mP,u_count,x_count,jA,ent,first,
  ny,tuple(dist),other)
def cm(data,mode,line_size,eol):
 raw=dF(data,mode)
 (dollar,quote,mP,u_count,x_count,jA,ent,first,ny,
  dist,other)=iu(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fx(byte,mode).encode("ascii")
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
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mP,u_count,x_count,jA,ent,first,
  n7,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,ny,dist,other)
 return body,encoded_chars,stats,lines
def fw(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cm(data,alphabet_mode,line_size,eol)
def b3(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eJ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gs:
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
 back=bytes(out);again,_c,_s,_l=cm(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def l0(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=fw(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nK,u_count,x_count,octal_digit_count,
  jv,i7,n7,ke,max_line_len,mean_line_len
  ,mk,ov,rf)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nK,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mk,"other_body_chars":8*rf,"line_crlfs":8*len(eol)*
  n7,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qy
  else 8*len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=b3(ht,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"octal",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nK)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",i7),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mk),("digit_distribution",ov),("other_body_chars",
  rf),("body_chars",kT))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"octal_text":text,"escape_chars":jv,"octal_data":
  payload,"octal_encoded":rU}
cR=("octalesc",)
def ir(byte,mode):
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
def fu(data,mode):
 return"".join(ir(byte,mode)for byte in data).encode("ascii")
def gA(mode):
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
def mH(raw,mode):
 l3=mode in cR;dist=[0]*(8 if l3 else 16);ent=0
 first= -1;dollar=0;quote=0;mP=0;u_count=0;x_count=0;jA=0;ny=0
 pat=gA(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mP+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if l3:
    jA+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ny+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mP-u_count-x_count-jA-ny
 return(dollar,quote,mP,u_count,x_count,jA,ent,first,
  ny,tuple(dist),other)
def dC(data,mode,line_size,eol):
 raw=fu(data,mode)
 (dollar,quote,mP,u_count,x_count,jA,ent,first,ny,
  dist,other)=mH(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ir(byte,mode).encode("ascii")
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
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mP,u_count,x_count,jA,ent,first,
  n7,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,ny,dist,other)
 return body,encoded_chars,stats,lines
def iq(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dC(data,alphabet_mode,line_size,eol)
def cZ(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gA(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cR:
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
 back=bytes(out);again,_c,_s,_l=dC(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p1(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=iq(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nK,u_count,x_count,octal_digit_count,
  jv,i7,n7,ke,max_line_len,mean_line_len
  ,mk,ov,rf)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nK,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mk,"other_body_chars":8*rf,"line_crlfs":8*len(eol)*
  n7,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qy
  else 8*len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=cZ(ht,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"hex",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nK)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",i7),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mk),("digit_distribution",ov),("other_body_chars",
  rf),("body_chars",kT))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"hex_text":text,"escape_chars":jv,"hex_data":
  payload,"hex_encoded":rU}
fj=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bK=("octalesc",)
def eF(byte,mode):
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
def cU(data,mode):
 return"".join(eF(byte,mode)for byte in data).encode("ascii")
def dw(mode):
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
def eD(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gv(raw,mode):
 iR=mode in fj;l3=mode in bK
 if iR:
  dist=[0]*2
 elif l3:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;mP=0;zero_count=0;x_count=0
 jA=0;ny=0;g7=0;pat=dw(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eD(m,mode);b_count+=token.count(98)
   mP+=token.count(92);x_count+=token.count(120)
   if iR:
    g7+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l3:
    jA+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ny+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-mP-zero_count-x_count-jA\
  -ny
 return(b_count,one_count,mP,zero_count,x_count,jA,ent,
  first,ny,tuple(dist),other,g7)
def b0(data,mode,line_size,eol):
 raw=cU(data,mode)
 (b_count,one_count,mP,zero_count,x_count,jA,ent,first,
  ny,dist,other,g7)=gv(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eF(byte,mode).encode("ascii")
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
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,mP,zero_count,x_count,jA,ent,
  first,n7,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,ny,dist,other,g7)
 return body,encoded_chars,stats,lines
def eE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b0(data,alphabet_mode,line_size,eol)
def bL(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dw(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eD(m,mode)
   if mode in fj:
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
def iQ(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=eE(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nK,zero_count,x_count,octal_digit_count,
  jv,i7,n7,ke,max_line_len,mean_line_len
  ,mk,ov,rf,binary_digit_count)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nK,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mk,"other_body_chars":8*rf,
  "line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qy else 8*len(jh),"footer_crlf":0 if
  qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=bL(ht,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"binary",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nK),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",i7),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mk),(
  "digit_distribution",ov),("other_body_chars",rf),(
  "body_chars",kT),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"binary_text":text,"escape_chars":jv,"binary_data"
  :payload,"binary_encoded":rU}
em=("primary","boundary","check","minimal","chrprint")
bx=("primary","boundary","check","minimal","chrprint",
 "dent")
bs=("binesc",);by=("octalesc",)
def dB(byte,mode):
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
def cj(data,mode):
 return"".join(dB(byte,mode)for byte in data).encode("ascii"
  )
def cW(mode):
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
def dz(m,mode):
 return m.group(1)
def fo(raw,mode):
 hm=mode in bx;iR=mode in bs
 l3=mode in by
 if hm:
  dist=[0]*10
 elif iR:
  dist=[0]*2
 elif l3:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;mP=0;binary_digit_count=0
 x_count=0;jA=0;ny=0;pat=cW(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dz(m,mode);d_count+=token.count(100)
   mP+=token.count(92);x_count+=token.count(120)
   if hm:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iR:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif l3:
    jA+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ny+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-mP-binary_digit_count-x_count\
  -jA-ny
 total_digit_count=decimal_digit_count+binary_digit_count+jA+ny
 return(d_count,decimal_digit_count,mP,binary_digit_count,x_count,
  jA,ent,first,ny,tuple(dist),other,total_digit_count)
def bM(data,mode,line_size,eol):
 raw=cj(data,mode)
 (d_count,decimal_digit_count,mP,binary_digit_count,x_count,
  jA,ent,first,ny,dist,other,total_digit_count)=fo(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dB(byte,mode).encode("ascii")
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
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,mP,binary_digit_count,x_count,
  jA,ent,first,n7,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,ny,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dA(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bM(data,alphabet_mode,line_size,eol)
def bD(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cW(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dz(m,mode)
   if mode in em:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bs:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in by:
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
def hl(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=dA(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nK,binary_digit_count,x_count,
  octal_digit_count,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,
  total_digit_count)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nK,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mk,"other_body_chars":8*
  rf,"line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qy else 8*len(jh),
  "footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=bD(ht,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"decimal",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nK),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  i7),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mk),("digit_distribution",
  ov),("other_body_chars",rf),("body_chars",kT),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"decimal_text":text,"escape_chars":jv,
  "decimal_data":payload,"decimal_encoded":rU}
et=("primary","boundary","check","minimal","chrprint")
bB=("primary","boundary","check","minimal","chrprint")
bc=("descesc","dent");bv=("binesc",)
bC=("octalesc",)
def dP(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def c9(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dR(byte,mode):
 if mode=="minimal":
  return"\\t"+c9(byte)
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
  return"\\t"+dP(byte)
 return"\\t"+dP(byte)
def ct(data,mode):
 return"".join(dR(byte,mode)for byte in data).encode("ascii"
  )
def da(mode):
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
def ca(m,mode):
 return m.group(1)
def fE(raw,mode):
 h9=mode in bB
 hm=mode in bc
 iR=mode in bv;l3=mode in bC
 if h9:
  dist=[0]*3
 elif hm:
  dist=[0]*10
 elif iR:
  dist=[0]*2
 elif l3:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;mP=0;decimal_digit_count=0
 x_count=0;jA=0;ny=0;pat=da(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ca(m,mode)
   t_count+=token.count(116);mP+=token.count(92);x_count+=token.count(120)
   if h9:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hm:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iR:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l3:
    jA+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ny+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-mP-decimal_digit_count\
  -x_count-jA-ny
 total_digit_count=ternary_digit_count+decimal_digit_count+jA+ny
 return(t_count,ternary_digit_count,mP,decimal_digit_count,x_count
  ,jA,ent,first,ny,tuple(dist),other,total_digit_count)
def bR(data,mode,line_size,eol):
 raw=ct(data,mode)
 (t_count,ternary_digit_count,mP,decimal_digit_count,x_count,
  jA,ent,first,ny,dist,other,total_digit_count)=fE(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dR(byte,mode).encode("ascii")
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
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,mP,decimal_digit_count,x_count
  ,jA,ent,first,n7,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,ny,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bR(data,alphabet_mode,line_size,eol)
def bH(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=da(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ca(m,mode)
   if mode in et:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bv:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bC:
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
def h8(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=dQ(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nK,decimal_digit_count,x_count,
  octal_digit_count,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,
  total_digit_count)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nK,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mk,"other_body_chars":8*
  rf,"line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qy else 8*len(jh),
  "footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=bH(ht,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"ternary",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nK),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  i7),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mk),("digit_distribution",
  ov),("other_body_chars",rf),("body_chars",kT),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"ternary_text":text,"escape_chars":jv,
  "ternary_data":payload,"ternary_encoded":rU}
cg=("primary","boundary","check","minimal","chrprint")
a4=("primary","boundary","check","minimal",
 "chrprint")
aZ=("ternesc",);aY=("descesc","dent")
a2=("binesc",);a5=("octalesc",)
def b4(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bO(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aW(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def b6(byte,mode):
 if mode=="minimal":
  return"\\q"+bO(byte)
 if mode=="ternesc":
  return"\\t"+aW(byte)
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
  return"\\q"+b4(byte)
 return"\\q"+b4(byte)
def bF(data,mode):
 return"".join(b6(byte,mode)for byte in data).encode(
  "ascii")
def bP(mode):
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
def bw(m,mode):
 return m.group(1)
def c6(raw,mode):
 ef=mode in a4
 h9=mode in aZ
 hm=mode in aY
 iR=mode in a2
 l3=mode in a5
 if ef:
  dist=[0]*4
 elif h9:
  dist=[0]*3
 elif hm:
  dist=[0]*10
 elif iR:
  dist=[0]*2
 elif l3:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;mP=0;ternary_digit_count=0
 x_count=0;jA=0;ny=0;pat=bP(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bw(m,mode)
   q_count+=token.count(113);mP+=token.count(92);x_count+=token.count(120)
   if ef:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif h9:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hm:
    for c in digits:
     dist[c-48]+=1
   elif iR:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l3:
    jA+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ny+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-mP-ternary_digit_count\
  -x_count-jA-ny
 total_digit_count=quaternary_digit_count+ternary_digit_count+jA\
  +ny
 return(q_count,quaternary_digit_count,mP,ternary_digit_count,
  x_count,jA,ent,first,ny,tuple(dist),other,
  total_digit_count)
def bq(data,mode,line_size,eol):
 raw=bF(data,mode)
 (q_count,quaternary_digit_count,mP,ternary_digit_count,x_count,
  jA,ent,first,ny,dist,other,total_digit_count)=c6(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=b6(byte,mode).encode("ascii")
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
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,mP,ternary_digit_count,
  x_count,jA,ent,first,n7,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ny,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def b5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bq(data,alphabet_mode,line_size,eol)
def a8(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bP(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bw(m,mode)
   if mode in cg:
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
 back=bytes(out);again,_c,_s,_l=bq(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ee(seq,line_size=64,alphabet_mode="primary",hR
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=b5(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nK,ternary_digit_count,x_count,
  octal_digit_count,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,
  total_digit_count)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nK,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mk,
  "other_body_chars":8*rf,"line_crlfs":8*len(eol)*n7,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qy else 8*
  len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=a8(ht,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"quaternary",data_mode,n,8*len(jn),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nK),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  i7),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mk),("digit_distribution",
  ov),("other_body_chars",rf),("body_chars",kT),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"quaternary_text":text,"escape_chars":jv,
  "quaternary_data":payload,"quaternary_encoded":rU}
er=("primary","boundary","check","minimal","chrprint")
bz=("primary","boundary","check","minimal","chrprint")
a0=("quatesc",);bb=("ternesc",)
ba=("descesc","dent");bu=("binesc",)
bA=("octalesc",)
def dI(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def c7(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aX(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def a9(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dK(byte,mode):
 if mode=="minimal":
  return"\\5"+c7(byte)
 if mode=="quatesc":
  return"\\q"+aX(byte)
 if mode=="ternesc":
  return"\\t"+a9(byte)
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
  return"\\5"+dI(byte)
 return"\\5"+dI(byte)
def co(data,mode):
 return"".join(dK(byte,mode)for byte in data).encode("ascii"
  )
def c8(mode):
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
def b7(m,mode):
 return m.group(1)
def fy(raw,mode):
 hW=mode in bz
 ef=mode in a0
 h9=mode in bb
 hm=mode in ba
 iR=mode in bu;l3=mode in bA
 if hW:
  dist=[0]*5
 elif ef:
  dist=[0]*4
 elif h9:
  dist=[0]*3
 elif hm:
  dist=[0]*10
 elif iR:
  dist=[0]*2
 elif l3:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;mP=0
 quaternary_digit_count=0;x_count=0;jA=0;ny=0
 pat=c8(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b7(m,mode)
   if hW:
    five_count+=token.count(53)
   mP+=token.count(92);x_count+=token.count(120)
   if hW:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ef:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif h9:
    for c in digits:
     dist[c-48]+=1
   elif hm:
    for c in digits:
     dist[c-48]+=1
   elif iR:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l3:
    jA+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ny+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-mP-quaternary_digit_count\
  -x_count-jA-ny
 total_digit_count=senary_digit_count+quaternary_digit_count+jA+ny
 return(five_count,senary_digit_count,mP,quaternary_digit_count,
  x_count,jA,ent,first,ny,tuple(dist),other,
  total_digit_count)
def bQ(data,mode,line_size,eol):
 raw=co(data,mode)
 (five_count,senary_digit_count,mP,quaternary_digit_count,x_count,
  jA,ent,first,ny,dist,other,total_digit_count)=fy(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dK(byte,mode).encode("ascii")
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
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,mP,quaternary_digit_count,
  x_count,jA,ent,first,n7,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ny,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bQ(data,alphabet_mode,line_size,eol)
def bG(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=c8(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b7(m,mode)
   if mode in er:
    value=int(digits,5)
   elif mode in a0:
    value=int(digits,4)
   elif mode in bb:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bu:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bA:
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
 back=bytes(out);again,_c,_s,_l=bQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hV(seq,line_size=64,alphabet_mode="primary",hR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=dJ(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nK,quaternary_digit_count,x_count,
  octal_digit_count,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,
  total_digit_count)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nK,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mk,
  "other_body_chars":8*rf,"line_crlfs":8*len(eol)*n7,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qy else 8*
  len(jh),"footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=bG(ht,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"quinary",data_mode,n,8*len(jn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nK),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",i7),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mk),("digit_distribution",ov),("other_body_chars",
  rf),("body_chars",kT),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"quinary_text":text,"escape_chars":jv,
  "quinary_data":payload,"quinary_encoded":rU}
bt=("primary","boundary","check","minimal","chrprint")
aS=("primary","boundary","check","minimal",
 "chrprint")
ab=("icositriesc",)
ak=("icosididesc",)
al=("icosihenesc",)
aK=("icosaesc",)
ai=("enneaesc",)
at=("octaesc",)
aj=("heptaesc",)
ar=("hexaesc",)
am=("pentaesc",)
an=("tetraesc",)
aB=("triesc",)
az=("duoesc",);aF=("unesc",)
aQ=("nonesc",);aE=("octesc",)
aA=("septesc",);aR=("senesc",)
aL=("quinesc",)
au=("quatesc",)
aM=("ternesc",)
aJ=("descesc","dent")
aP=("binesc",);aT=("octalesc",)
def bn(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMN"[v%24]);v//=24
 return"".join(reversed(out))
def a6(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJKLMN"[v%24]);v//=24
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLM"[v%23]);v//=23
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def af(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def aG(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def ap(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def ad(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def ao(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def ah(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def ay(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def aD(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aN(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aC(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def ax(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aO(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aH(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aq(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aI(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bp(byte,mode):
 if mode=="minimal":
  return"\\k"+a6(byte)
 if mode=="icositriesc":
  return"\\g"+aa(byte)
 if mode=="icosididesc":
  return"\\v"+ae(byte)
 if mode=="icosihenesc":
  return"\\w"+af(byte)
 if mode=="icosaesc":
  return"\\i"+aG(byte)
 if mode=="enneaesc":
  return"\\n"+ac(byte)
 if mode=="octaesc":
  return"\\o"+ap(byte)
 if mode=="heptaesc":
  return"\\e"+ad(byte)
 if mode=="hexaesc":
  return"\\h"+ao(byte)
 if mode=="pentaesc":
  return"\\p"+ag(byte)
 if mode=="tetraesc":
  return"\\q"+ah(byte)
 if mode=="triesc":
  return"\\t"+ay(byte)
 if mode=="duoesc":
  return"\\d"+av(byte)
 if mode=="unesc":
  return"\\u"+aD(byte)
 if mode=="nonesc":
  return"\\9"+aN(byte)
 if mode=="octesc":
  return"\\8"+aC(byte)
 if mode=="septesc":
  return"\\7"+ax(byte)
 if mode=="senesc":
  return"\\6"+aO(byte)
 if mode=="quinesc":
  return"\\5"+aH(byte)
 if mode=="quatesc":
  return"\\q"+aq(byte)
 if mode=="ternesc":
  return"\\t"+aI(byte)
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
  return"\\k"+bn(byte)
 return"\\k"+bn(byte)
def a3(data,mode):
 return"".join(bp(byte,mode)for byte in data).encode(
  "ascii")
def a7(mode):
 if mode=="minimal":
  return re.compile(
   rb"\\k(0|[1-9ABCDEFGHIJKLMN][0-9ABCDEFGHIJKLMN]{0,1})")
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
 return re.compile(rb"\\k([0-9ABCDEFGHIJKLMN]{2})")
def a1(m,mode):
 return m.group(1)
def bE(raw,mode):
 bY=mode in aS
 cL=mode in ab
 dj=mode in ak
 dk=mode in al
 hA=mode in aK
 de=mode in ai
 eb=mode in at
 dg=mode in aj
 d9=mode in ar
 dn=mode in am
 dq=mode in an
 fd=mode in aB
 eZ=mode in az
 gl=mode in aF
 jz=mode in aQ
 f6=mode in aE
 fa=mode in aA
 jM=mode in aR
 hW=mode in aL
 ef=mode in au
 h9=mode in aM
 hm=mode in aJ
 iR=mode in aP
 l3=mode in aT
 if bY:
  dist=[0]*24
 elif cL:
  dist=[0]*23
 elif dj:
  dist=[0]*22
 elif dk:
  dist=[0]*21
 elif hA:
  dist=[0]*20
 elif de:
  dist=[0]*19
 elif eb:
  dist=[0]*18
 elif dg:
  dist=[0]*17
 elif d9:
  dist=[0]*16
 elif dn:
  dist=[0]*15
 elif dq:
  dist=[0]*14
 elif fd:
  dist=[0]*13
 elif eZ:
  dist=[0]*12
 elif gl:
  dist=[0]*11
 elif jz:
  dist=[0]*9
 elif f6:
  dist=[0]*8
 elif fa:
  dist=[0]*7
 elif jM:
  dist=[0]*6
 elif hW:
  dist=[0]*5
 elif ef:
  dist=[0]*4
 elif h9:
  dist=[0]*3
 elif hm:
  dist=[0]*10
 elif iR:
  dist=[0]*2
 elif l3:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;k_count=0;icositetradary_digit_count=0;mP=0
 icositridary_digit_count=0;x_count=0;jA=0;ny=0
 pat=a7(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a1(m,mode)
   if bY:
    k_count+=token.count(107)
   mP+=token.count(92);x_count+=token.count(120)
   if bY:
    icositetradary_digit_count+=len(digits)
    for c in digits:
     dist[23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cL:
    icositridary_digit_count+=len(digits)
    for c in digits:
     dist[22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dj:
    for c in digits:
     dist[21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dk:
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif hA:
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif de:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif eb:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dg:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif d9:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dn:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dq:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif fd:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eZ:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif gl:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif jz:
    for c in digits:
     dist[c-48]+=1
   elif f6:
    for c in digits:
     dist[c-48]+=1
   elif fa:
    for c in digits:
     dist[c-48]+=1
   elif jM:
    for c in digits:
     dist[c-48]+=1
   elif hW:
    for c in digits:
     dist[c-48]+=1
   elif ef:
    for c in digits:
     dist[c-48]+=1
   elif h9:
    for c in digits:
     dist[c-48]+=1
   elif hm:
    for c in digits:
     dist[c-48]+=1
   elif iR:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l3:
    jA+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ny+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-k_count-icositetradary_digit_count-mP-icositridary_digit_count\
  -x_count-jA-ny
 total_digit_count=icositetradary_digit_count+icositridary_digit_count+jA\
  +ny
 return(k_count,icositetradary_digit_count,mP,
  icositridary_digit_count,x_count,jA,ent,first,ny,tuple(
  dist),other,total_digit_count)
def aV(data,mode,line_size,eol):
 raw=a3(data,mode)
 (k_count,icositetradary_digit_count,mP,icositridary_digit_count,
  x_count,jA,ent,first,ny,dist,other,total_digit_count)=bE(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bp(byte,mode).encode("ascii")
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
 n7=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(k_count,icositetradary_digit_count,mP,
  icositridary_digit_count,x_count,jA,ent,first,n7,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,ny,dist,other,total_digit_count)
 return body,encoded_chars,stats,lines
def bo(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aV(data,alphabet_mode,line_size,eol)
def aU(body,mode,line_size,eol,nI):
 if not body:
  return b""if not nI else None
 pB=[];pos=0
 for idx,ln in enumerate(nI):
  rI=body[pos:pos+ln]
  if len(rI)!=ln:
   return None
  pos+=ln;pB.append(rI)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pB:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pB)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=a7(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a1(m,mode)
   if mode in bt:
    value=int(digits,24)
   elif mode in ab:
    value=int(digits,23)
   elif mode in ak:
    value=int(digits,22)
   elif mode in al:
    value=int(digits,21)
   elif mode in aK:
    value=int(digits,20)
   elif mode in ai:
    value=int(digits,19)
   elif mode in at:
    value=int(digits,18)
   elif mode in aj:
    value=int(digits,17)
   elif mode in ar:
    value=int(digits,16)
   elif mode in am:
    value=int(digits,15)
   elif mode in an:
    value=int(digits,14)
   elif mode in aB:
    value=int(digits,13)
   elif mode in az:
    value=int(digits,12)
   elif mode in aF:
    value=int(digits,11)
   elif mode in aQ:
    value=int(digits,9)
   elif mode in aE:
    value=int(digits,8)
   elif mode in aA:
    value=int(digits,7)
   elif mode in aR:
    value=int(digits,6)
   elif mode in aL:
    value=int(digits,5)
   elif mode in au:
    value=int(digits,4)
   elif mode in aM:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aP:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aT:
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
 back=bytes(out);again,_c,_s,_l=aV(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def bX(seq,line_size=64,alphabet_mode="primary",
 hR="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gK(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mV(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oy=(data_bits+7)//8;data_bytes=dict_bytes+oy
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oy*8-data_bits)).to_bytes(oy,"big")if oy else b""
  else:
   sym=bytes(oy)
  payload=dictionary+sym;byte_pad=oy*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jo=(f"-----begin {member_name}-----")
  jh=(f"-----end {member_name}-----")
 else:
  jo=(f"-----BEGIN {member_name}-----")
  jh=(f"-----END {member_name}-----")
 jn=jo.encode()+eol;jg=jh.encode()+eol
 rU,kT,stats,lines=bo(payload,
  alphabet_mode,line_size,eol)
 (k_count,icositetradary_digit_count,nK,icositridary_digit_count,
  x_count,octal_digit_count,jv,i7,n7,ke,
  max_line_len,mean_line_len,mk,ov,rf,
  total_digit_count)=stats
 n5=len(lines)
 qy=container_mode in("no_header_footer","header_footer_excluded")
 lg=b""if qy else jn
 li=b""if qy else jg;body=rU+(eol if lines else b"")
 text=lg+body+li
 split={"header":0 if qy else 8*len(jo),"header_crlf":0 if
  qy else 8*len(eol),"g_chars":8*k_count,
  "icositetradary_digit_chars":8*icositetradary_digit_count,
  "backslash_chars":8*nK,"icositridary_digit_chars":8*
  icositridary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mk,"other_body_chars":8*
  rf,"line_crlfs":8*len(eol)*n7,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qy else 8*len(jh),
  "footer_crlf":0 if qy else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hT=data_bits;jm=total-hT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qy:
   if not raw.startswith(jn):
    ok=False
   raw=raw[len(jn):]
   if not raw.endswith(jg):
    ok=False
   raw=raw[:len(raw)-len(jg)]if jg else raw
  ht=raw
  if ht!=body:
   ok=False
  hS=aU(ht,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hS is None:
   ok=False;hS=b""
  k2=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hS)!=k2:
   ok=False
  if alphabet_mode=="check":
   if len(hS)<4:
    ok=False;hS=b""
   else:
    body,chk=(hS[:-4],hS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hS=body
  if hS!=payload:
   ok=False
  if len(hS)!=data_bytes:
   ok=False
  fork=hS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kS=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kS+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kS))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jm/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jm\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oa=((0,n,"icosididary",data_mode,n,8*len(jn),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jo,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n5,len(jn),kT,n7,byte_pad,len
  (text),kT,n5,jv,len(jg),len(
  jg),len(text),line_size,data_mode,len(jn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jo.encode()),tuple(jh.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jn)),("data_bytes",data_bytes),("lines",
  n5),("encoded_chars",kT),("line_breaks",n7),(
  "escape_count",jv),("text_bytes",len(text)),("k_count",k_count
  ),("icositetradary_digit_count",icositetradary_digit_count),(
  "backslase_count",nK),("icositridary_digit_count",
  icositridary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",i7),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mk),("digit_distribution",ov),("other_body_chars",
  rf),("body_chars",kT),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jm,"preamble":jm,
  "payload":hT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oa,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jm,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n7,"archive_pad_bytes":n7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n5,kT,n7,kT),
  "trailer_hex":(tuple(jg),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jn),"main_block":len
  (jn),"file_block":len(jn),"archive_block_bytes":len(
  jn)+len(jg),"dir_offset":len(jn),
  "dir_length":n5,"offsets":(len(jn),),"header_bytes":
  jn,"icositetradary_text":text,"escape_chars":jv,
  "icositetradary_data":payload,"icositetradary_encoded":rU}
def br(ids):
 key=tuple(ids)
 if key in eq:
  return eq[key]
 result=aw(list(ids));eq[key]=result
 return result
def aw(ids):
 freq=ji(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=do(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=bX(ids)
 cf=float(bX(ids,alphabet_mode=
  "icositriesc")["total"])
 cJ=float(bX(ids,alphabet_mode=
  "icosididesc")["total"])
 cK=float(bX(ids,alphabet_mode=
  "icosihenesc")["total"])
 fY=float(bX(ids,alphabet_mode="icosaesc")[
  "total"])
 cB=float(bX(ids,alphabet_mode="enneaesc"
  )["total"])
 dm=float(bX(ids,alphabet_mode="octaesc")[
  "total"])
 cI=float(bX(ids,alphabet_mode="heptaesc"
  )["total"])
 dh=float(bX(ids,alphabet_mode="hexaesc")[
  "total"])
 cN=float(bX(ids,alphabet_mode="pentaesc"
  )["total"])
 cP=float(bX(ids,alphabet_mode="tetraesc"
  )["total"])
 eh=float(bX(ids,alphabet_mode="triesc")[
  "total"])
 d0=float(bX(ids,alphabet_mode="duoesc")[
  "total"])
 fh=float(bX(ids,alphabet_mode="unesc")[
  "total"])
 hN=float(bX(ids,alphabet_mode="nonesc")[
  "total"])
 e4=float(bX(ids,alphabet_mode="octesc")[
  "total"])
 eg=float(bX(ids,alphabet_mode="septesc")[
  "total"])
 hY=float(bX(ids,alphabet_mode="senesc")[
  "total"])
 f9=float(hV(ids)["total"])
 dp=float(ee(ids)["total"])
 gh=float(h8(ids)["total"])
 fJ=float(hl(ids)["total"])
 g8=float(iQ(ids)["total"])
 nz=float(p1(ids)["total"]);jB=float(l0(ids)["total"])
 jR=float(me(ids)["total"])
 jF=float(l9(ids)["total"]);p6=float(r9(ids)["total"])
 m7=float(pF(ids)["total"]);lv=float(nx(ids)["total"])
 mo=float(oF(ids)["total"]);ms=float(oH(ids)["total"])
 l7=float(od(ids)["total"]);n9=float(qK(ids)["total"])
 qO=float(sF(ids)["total"]);g5=float(iN(ids)["total"])
 oN=float(rp(ids)["total"])
 g0=float(iI(ids)["total"])
 g2=float(iK(ids)["total"])
 g1=float(iJ(ids)["total"])
 g4=float(iM(ids)["total"])
 gY=float(iG(ids)["total"])
 gZ=float(iH(ids)["total"])
 g3=float(iL(ids)["total"])
 mz=float(oM(ids)["total"]);oL=float(rn(ids)["total"])
 oI=float(rk(ids)["total"]);nB=float(p3(ids)["total"])
 nA=float(p2(ids)["total"]);nu=float(pY(ids)["total"])
 oJ=float(rl(ids)["total"]);n8=float(qJ(ids)["total"])
 oS=float(rr(ids)["total"]);mN=float(pp(ids)["total"])
 nH=float(qc(ids)["total"]);mO=float(pq(ids)["total"])
 mU=float(px(ids)["total"]);oi=float(qP(ids)["total"])
 po=float(rA(ids)["total"]);kR=float(m6(ids)["total"])
 oB=float(rc(ids)["total"])
 hZ=float(jP(ids)["total"])
 oQ=float(rq(ids)["total"]);mA=float(oR(ids)["total"])
 lk=float(nw(ids)["total"]);ro=float(tc(ids)["total"])
 iW=float(kE(ids)["total"]);nW=float(qp(ids)["total"])
 eR=float(fF(ids,0.5)[0])if n else 0.0
 jx=float(lK(ids)["total"])
 lL=float(nU(ids)["total"]);lI=float(nR(ids)["total"])
 nQ=float(ql(ids)["total"]);lJ=float(nS(ids)["total"])
 nT=float(qn(ids)["total"])
 h4=float(jU(ids)["total"])
 nP=float(qi(ids)["total"]);mB=float(oT(ids)["total"])
 ha=float(iV(ids)["total"])
 fK=float(hn(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rS=kW(ids)
 pm_c=sA(ids);gol=jk(ids);rans_c=oh(ids);tans_c=oA(ids)
 nG,_,_=hz(freq)
 lw=float(sum(f*nG[x]for x,f in freq.items()))
 ge=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sb=n*h_bits;_,qk=sf(ids);bwt=pw(ids);ppm=qM(ids)
 ctw=pG(ids);rep=e8(ids);dmc=pM(ids)
 lM=float(nV(ids)["total"])
 hP=[("icositetradary",b_lz),("icositridary",cf
  ),("icosididary",cJ),("icosihenary",cK),(
  "icosary",fY),("enneadecary",cB),(
  "octodecary",dm),("heptadecary",cI),(
  "hexadecary",dh),("pentadecary",cN),(
  "tetradecary",cP),("tridecary",eh),(
  "duodecary",d0),("undecary",fh),("nonary",
  hN),("octonary",e4),("septenary",eg)
  ,("senary",hY),("quinary",f9),("quaternary",
  dp),("ternary",gh),("decimal",fJ),(
  "binary",g8),("hex",nz),("octal",jB),("shell"
  ,jR),("regex",jF),("js",p6),("css",m7),(
  "hent",lv),("uesc",mo),("utf7",ms),("puny",
  l7),("pct",n9),("qp",qO),("base91",g5),(
  "z85",oN),("base45",g0),("base62",g2),(
  "base58",g1),("base85",g4),("base16",gY),
  ("base32",gZ),("base64",g3),("yenc",mz),(
  "xxe",oL),("uue",oI),("hqx",nB),("hog",nA),
  ("grp",nu),("wad",oJ),("pak",n8),("zoo",oS)
  ,("arc",mN),("lha",nH),("arj",mO),("cab",mU
  ),("rar",oi),("ar",po),("cpio",kR),("tar",
  oB),("7z",hZ),("zip",oQ),("zlib",mA),(
  "gzip",lk),("xz",ro),("bzip2",iW),("lzx",
  nW),("lznt1",jx),("lzrw",lL),("lzjb",lI
  ),("lzf",nQ),("lzma",lJ),("lzo",nT),("snappy",
  h4),("lz4",nP),("zstd",mB),("brotli",
  ha),("deflate",fK),("lzss",lM),("lzw",
  float(qo(ids)["total"])),("lz77",lM),("adaptive_huffman",
  float(fG(ids))),("elias_delta",float(rS["totals"][
  "delta"])),("elias_gamma",float(rS["totals"]["gamma"])),(
  "elias_omega",float(rS["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",lw),
  ("shannon_length",ge),("fixed_length",float(n*mV(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",sb),(
  "arithmetic_terminated",sb+2 if n else 0.0),("adaptive_arithmetic"
  ,eR),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",qk)]
 iZ=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hP)
 elems=core["elements"];counts=core["counts"];nM=counts.get("literal",0)
 rep_n=0;k3=0;sY=nM;hH=core["archive_blocks"]
 ff=core["extra_n"];rF=core["chunks"]
 def ox(vals):
  return(r12(sn(vals)),r12(n1(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sB(vals)))
 def nc(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kM(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qe=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 sd=sorted(qe,key=lambda r:(-r[1],repr(r[0])))[:10]
 lE=sorted(qe,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mV(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mg=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "g_chars",split["g_chars"]),("icositetradary_digit_chars",split[
  "icositetradary_digit_chars"]),("backslash_chars",split[
  "backslash_chars"]),("icositridary_digit_chars",split[
  "icositridary_digit_chars"]),("x_chars",split["x_chars"]),(
  "octal_digit_chars",split["octal_digit_chars"]),("hex_digit_chars",
  split["hex_digit_chars"]),("other_body_chars",split["other_body_chars"]
  ),("line_crlfs",split["line_crlfs"]),("final_crlf",split["final_crlf"])
  ,("footer",split["footer"]),("footer_crlf",split["footer_crlf"]),))
 sR=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];iX=[e[6]for e in elems]
 f8=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sb),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),sY,nM,rep_n,k3,rF,
  hH,ff,n,r12(ratio(sY,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+k3,sY)),ox(ml_vals),ox(of_vals)
  ,ox(iX),nc(ml_vals),nc(of_vals),nc
  (core["rep_slots"]),nc([e[2]for e in elems]),mg,(core[
  "wlit"],core["chunk_size"],core["window"]),(rF,hH,
  ff),(sY,rF,n),tuple(sd),tuple(lE),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sR,kM((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kM((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rF,rF),("header_block",hH,rF),(
  "extra_block",ff,rF),("token",sY,sY),(
  "literal",nM,sY),("rep_match",rep_n,sY),(
  "explicit_match",k3,sY),("match",rep_n+k3,sY)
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
 jX=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jD,prev=[],None
 for k in ks:
  pc=bX(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rO=(0.0,)*6
  else:
   rO=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jD.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rO);prev=vals
 bJ=(f8,iZ,jX,tuple(
  jD))
 primary=per_token
 def jY(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=bX(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kF(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 ia=[jY("line_76",line_size=76),jY("line_72",
  line_size=72),jY("no_wrapping",line_size=0),jY(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jY
  ("minimal_icositetradary",alphabet_mode="minimal"),jY(
  "icositridary_escape",alphabet_mode="icositriesc"),jY(
  "icosididary_escape",alphabet_mode="icosididesc"),jY(
  "icosihenary_escape",alphabet_mode="icosihenesc"),jY(
  "icosary_escape",alphabet_mode="icosaesc"),jY(
  "enneadecary_escape",alphabet_mode="enneaesc"),jY(
  "octodecary_escape",alphabet_mode="octaesc"),jY(
  "heptadecary_escape",alphabet_mode="heptaesc"),jY(
  "hexadecary_escape",alphabet_mode="hexaesc"),jY(
  "pentadecary_escape",alphabet_mode="pentaesc"),jY(
  "tetradecary_escape",alphabet_mode="tetraesc"),jY(
  "tridecary_escape",alphabet_mode="triesc"),jY(
  "duodecary_escape",alphabet_mode="duoesc"),jY(
  "undecary_escape",alphabet_mode="unesc"),jY("nonary_escape",
  alphabet_mode="nonesc"),jY("octonary_escape",alphabet_mode=
  "octesc"),jY("septenary_escape",alphabet_mode="septesc"),
  jY("senary_escape",alphabet_mode="senesc"),jY(
  "quinary_escape",alphabet_mode="quinesc"),jY(
  "quaternary_escape",alphabet_mode="quatesc"),jY(
  "ternary_escape",alphabet_mode="ternesc"),jY("decimal_escape",
  alphabet_mode="descesc"),jY("decimal_entity",alphabet_mode=
  "dent"),jY("binary_escape",alphabet_mode="binesc"),jY
  ("hex_escape",alphabet_mode="hexesc"),jY("octal_escape",
  alphabet_mode="octalesc"),jY("shell_escape",alphabet_mode=
  "shellesc"),jY("regex_escape",alphabet_mode="regexesc"),
  jY("js_escape",alphabet_mode="jsesc"),jY("css_escape"
  ,alphabet_mode="cssesc"),jY("html_entity",alphabet_mode="hent"
  ),jY("chr_printable",alphabet_mode="chrprint"),jY(
  "checksum_double_sha256",alphabet_mode="check"),jY("lf",
  line_mode="lf"),jY("longer_label",label_mode="longer"),
  jY("no_header_footer",container_mode="no_header_footer"),
  jY("header_footer_excluded",container_mode=
  "header_footer_excluded"),jY("crlfs_excluded",container_mode=
  "crlfs_excluded"),jY("container_excluded",container_mode=
  "data_only"),jY("data_8bit",data_mode="byte8"),jY(
  "data_utf8_newline",data_mode="utf8"),jY("data_dictionary",
  data_mode="dictionary"),jY("reversed",list(reversed(ids))),
  jY("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jY("hapax_removed",[x for x in ids if x not in hapax]),
  jY("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  ia.append(jY(f"cap_{cap_k}_overflow",kF(
   cap_k)))
 half=n//2
 sv=[jY("first_half",ids[:half]),jY("second_half",
  ids[half:]),jY("even_positions",ids[1::2]),jY(
  "odd_positions",ids[0::2])]
 if hapax:
  nf=gK(hapax)[0];pN=[x for x in ids if x!=nf]
 else:
  pN=list(ids)
 rQ=[]
 for x in ids:
  rQ.append(x)
  if x in hapax:
   rQ.append(x)
 jN=[jY("drop_one_hapax_type",pN),jY(
  "duplicate_hapax",rQ)]
 variants=(tuple(ia),tuple(sv),tuple(jN))
 sgt=sT(freq)if n else{"h":0.0,"p0":0.0}
 q5=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mb(freq)[0];katz_h=hB(freq)[0];jm_h=kZ(jm_qs(freqs))
 kn_h,mkn_h,_=lB(freq);wb_h,oK,_=mv(freq)
 rW,qX,sd_b=dV(ids);huff_l=ratio(lw,n)
 os=ratio(ge,n);rZ=float(mV(v))if v>1 else 0.0
 iB=(fF(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qk,n)
 lz_c=len(lH(ids)["phrases"]);sh=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sC=ratio(sum(ppm["escape_counts"].values()),n)
 rW=[("icositetradary",ratio(b_lz,n)*ln2),("icositridary",ratio(
  cf,n)*ln2),("icosididary",ratio(cJ,n)*
  ln2),("icosihenary",ratio(cK,n)*ln2),("icosary",ratio(
  fY,n)*ln2),("enneadecary",ratio(cB,n)*ln2),(
  "octodecary",ratio(dm,n)*ln2),("heptadecary",ratio(
  cI,n)*ln2),("hexadecary",ratio(dh,n)*ln2),
  ("pentadecary",ratio(cN,n)*ln2),("tetradecary",ratio(
  cP,n)*ln2),("tridecary",ratio(eh,n)*ln2),(
  "duodecary",ratio(d0,n)*ln2),("undecary",ratio(
  fh,n)*ln2),("nonary",ratio(hN,n)*ln2),("octonary"
  ,ratio(e4,n)*ln2),("septenary",ratio(eg,n)*ln2
  ),("senary",ratio(hY,n)*ln2),("quinary",ratio(f9,n
  )*ln2),("quaternary",ratio(dp,n)*ln2),("ternary",ratio(
  gh,n)*ln2),("decimal",ratio(fJ,n)*ln2),("binary",
  ratio(g8,n)*ln2),("hex",ratio(nz,n)*ln2),("octal",
  ratio(jB,n)*ln2),("shell",ratio(jR,n)*ln2),("regex",
  ratio(jF,n)*ln2),("js",ratio(p6,n)*ln2),("css",ratio(
  m7,n)*ln2),("hent",ratio(lv,n)*ln2),("uesc",ratio(
  mo,n)*ln2),("utf7",ratio(ms,n)*ln2),("puny",ratio(
  l7,n)*ln2),("pct",ratio(n9,n)*ln2),("qp",ratio(qO,
  n)*ln2),("base91",ratio(g5,n)*ln2),("z85",ratio(oN,n)*
  ln2),("base45",ratio(g0,n)*ln2),("base62",ratio(g2,
  n)*ln2),("base58",ratio(g1,n)*ln2),("base85",ratio(
  g4,n)*ln2),("base16",ratio(gY,n)*ln2),("base32",
  ratio(gZ,n)*ln2),("base64",ratio(g3,n)*ln2),("yenc"
  ,ratio(mz,n)*ln2),("xxe",ratio(oL,n)*ln2),("uue",ratio(
  oI,n)*ln2),("hqx",ratio(nB,n)*ln2),("hog",ratio(nA
  ,n)*ln2),("grp",ratio(nu,n)*ln2),("wad",ratio(oJ,n)*ln2),
  ("pak",ratio(n8,n)*ln2),("zoo",ratio(oS,n)*ln2),("arc",
  ratio(mN,n)*ln2),("lha",ratio(nH,n)*ln2),("arj",ratio(
  mO,n)*ln2),("cab",ratio(mU,n)*ln2),("rar",ratio(oi
  ,n)*ln2),("ar",ratio(po,n)*ln2),("cpio",ratio(kR,n)*ln2),
  ("tar",ratio(oB,n)*ln2),("7z",ratio(hZ,n)*ln2),("zip",
  ratio(oQ,n)*ln2),("zlib",ratio(mA,n)*ln2),("gzip",ratio(
  lk,n)*ln2),("xz",ratio(ro,n)*ln2),("bzip2",ratio(
  iW,n)*ln2),("lzx",ratio(nW,n)*ln2),("lznt1",ratio(
  jx,n)*ln2),("lzrw",ratio(lL,n)*ln2),("lzjb",ratio(
  lI,n)*ln2),("lzf",ratio(nQ,n)*ln2),("lzma",ratio(
  lJ,n)*ln2),("lzo",ratio(nT,n)*ln2),("snappy",ratio(
  h4,n)*ln2),("lz4",ratio(nP,n)*ln2),("zstd",ratio(
  mB,n)*ln2),("brotli",ratio(ha,n)*ln2),("deflate",
  ratio(fK,n)*ln2),("lzss",ratio(lM,n)*ln2),("lzw",
  ratio(qo(ids)["total"],n)*ln2),("lz77",ratio(lM,n)*ln2),(
  "adaptive_huffman",ratio(fG(ids),n)*ln2),("elias_delta",
  ratio(rS["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rS[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rS["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sC),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sh),(
  "huffman",huff_l*ln2),("shannon_length",os*ln2),("fixed_length",
  rZ*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sb+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  iB*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",q5),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  oK),("perks",ho(freqs,ratio(1,v))[0]),("laplace",
  ho(freqs,1.0)[0]),("jeffreys",ho(freqs,0.5)[0]),(
  "wolpert_wolf",ho(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",ss(freqs)["primary"])]+rW
 l8={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sS=sd_b/ln2;entropy_comp=[]
 for label,val in rW:
  val_b=val if label in l8 else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sS)),r12(ratio(val_b-per_token,sS))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qX]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pH=m8=rL=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pH+=ratio(count,v)
  m8+=ratio(k*count,n)
  ns=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rL+=ns
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qj=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qj
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pH),r12(m8),r12(ns),r12(rL),r12(qj),r12
   (cum_lz),r12(sn([occ_lengths[i]for i in idx])),r12(sn([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rL+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sn([occ_lengths[i
  ]for i in gt_idx])),r12(sn([first_pos[x]for x in gt]))))
 m5=(h_bits,per_token)
 hp=gK(x for x,f in freq.items()if f>=3);per_id=[]
 sH,sG={},{}
 for ident in hp:
  f=freq[ident];p=ratio(f,n);op= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sx=list(ids);sx.remove(ident)
  ri=[x for x in ids if x!=ident]
  def leave(seq):
   q3=ji(seq)
   hb=(do(q3)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(bX(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,m5):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qD=leave(sx);typ,rh=leave(ri)
  sH[ident]=rh[1]-m5[1];sG[ident]=qD[1]-m5[1]
  kz=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(op),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kz),r12(ratio(kz,b_lz)))+occ+typ)
 if hp:
  mQ=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rB=[gK(x for x in hp if test(sH[x]))for
   test in mQ]
  ni=sorted(hp,key=lambda x:(-freq[x],repr(x)))
  pO=sorted(hp,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sH[x]),r12(sG[x])
    )
  eligible=(len(hp),stats4([sH[x]for x in hp]),
   stats4([sG[x]for x in hp]),[(len(bd),bd)for bd in
   rB],[entry(x)for x in ni[:10]],[entry(x)for x in pO[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(n1(vals)),r12(sB(vals))]
  bands={"above_mean":gK(x for x,f in freq.items()if f*v>n),
   "at_mean":gK(x for x,f in freq.items()if f*v==n),
   "below_mean":gK(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"icositetradary":bJ,"primary":
  r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mn(ids):
 freq=ji(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def nd():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def i3():
 out=[]
 for text in nd():
  out+=re.findall(r"analyze_results identifier-icositetradary-escape",
   text,flags=re.IGNORECASE)
 return out
def dZ():
 return sum(len(re.findall(r"identifier-icositetradary-escape",t,flags=re
  .IGNORECASE))for t in nd())
def test_analyze_results_identifier_icositetradary_escape_total():
 ids=cM();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_icositetradary_escape_maximum():
 ids=cM()
 assert max(ji(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gX(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_icositetradary_escape_minimum():
 ids=cM()
 assert min(ji(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gX(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_icositetradary_escape_plugin():
 sE=br(cM())
 assert sE["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_icositetradary_escape_primary():
 sE=br(cM())
 assert sE["icositetradary"]==EXPECTED_ICOSITETRADARY
 assert sE["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_ICOSITETRADARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","g_chars",
  "icositetradary_digit_chars","backslash_chars",
  "icositridary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==24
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_ICOSITETRADARY[1])==103
 assert EXPECTED_ICOSITETRADARY[1][0][0]=="icositetradary"
 assert EXPECTED_ICOSITETRADARY[1][1][0]=="icositridary"
 assert EXPECTED_ICOSITETRADARY[1][2][0]=="icosididary"
 assert EXPECTED_ICOSITETRADARY[1][3][0]=="icosihenary"
 assert EXPECTED_ICOSITETRADARY[1][4][0]=="icosary"
 assert EXPECTED_ICOSITETRADARY[1][5][0]=="enneadecary"
 assert EXPECTED_ICOSITETRADARY[1][6][0]=="octodecary"
 assert EXPECTED_ICOSITETRADARY[1][7][0]=="heptadecary"
 assert EXPECTED_ICOSITETRADARY[1][8][0]=="hexadecary"
 assert EXPECTED_ICOSITETRADARY[1][9][0]=="pentadecary"
 assert EXPECTED_ICOSITETRADARY[1][10][0]=="tetradecary"
 assert EXPECTED_ICOSITETRADARY[1][11][0]=="tridecary"
 assert EXPECTED_ICOSITETRADARY[1][12][0]=="duodecary"
 assert EXPECTED_ICOSITETRADARY[1][13][0]=="undecary"
 assert EXPECTED_ICOSITETRADARY[1][14][0]=="nonary"
 assert EXPECTED_ICOSITETRADARY[1][15][0]=="octonary"
 assert EXPECTED_ICOSITETRADARY[1][16][0]=="septenary"
 assert EXPECTED_ICOSITETRADARY[1][17][0]=="senary"
 assert EXPECTED_ICOSITETRADARY[1][18][0]=="quinary"
 assert EXPECTED_ICOSITETRADARY[1][19][0]=="quaternary"
 assert EXPECTED_ICOSITETRADARY[1][20][0]=="ternary"
 assert EXPECTED_ICOSITETRADARY[1][21][0]=="decimal"
 assert EXPECTED_ICOSITETRADARY[1][22][0]=="binary"
 assert EXPECTED_ICOSITETRADARY[1][23][0]=="hex"
 assert EXPECTED_ICOSITETRADARY[1][24][0]=="octal"
 assert EXPECTED_ICOSITETRADARY[1][25][0]=="shell"
 assert EXPECTED_ICOSITETRADARY[1][26][0]=="regex"
 assert EXPECTED_ICOSITETRADARY[1][27][0]=="js"
 assert EXPECTED_ICOSITETRADARY[1][28][0]=="css"
 assert EXPECTED_ICOSITETRADARY[1][29][0]=="hent"
 assert EXPECTED_ICOSITETRADARY[1][30][0]=="uesc"
 assert EXPECTED_ICOSITETRADARY[1][31][0]=="utf7"
 assert EXPECTED_ICOSITETRADARY[1][32][0]=="puny"
 assert EXPECTED_ICOSITETRADARY[1][33][0]=="pct"
 assert EXPECTED_ICOSITETRADARY[1][34][0]=="qp"
 assert EXPECTED_ICOSITETRADARY[1][35][0]=="base91"
 assert EXPECTED_ICOSITETRADARY[1][36][0]=="z85"
 assert EXPECTED_ICOSITETRADARY[1][37][0]=="base45"
 assert EXPECTED_ICOSITETRADARY[1][38][0]=="base62"
 assert EXPECTED_ICOSITETRADARY[1][39][0]=="base58"
 assert EXPECTED_ICOSITETRADARY[1][40][0]=="base85"
 assert EXPECTED_ICOSITETRADARY[1][41][0]=="base16"
 assert EXPECTED_ICOSITETRADARY[1][42][0]=="base32"
 assert EXPECTED_ICOSITETRADARY[1][43][0]=="base64"
 assert EXPECTED_ICOSITETRADARY[1][44][0]=="yenc"
 assert EXPECTED_ICOSITETRADARY[1][45][0]=="xxe"
 assert EXPECTED_ICOSITETRADARY[1][46][0]=="uue"
 assert EXPECTED_ICOSITETRADARY[1][47][0]=="hqx"
 assert EXPECTED_ICOSITETRADARY[1][48][0]=="hog"
 assert EXPECTED_ICOSITETRADARY[1][49][0]=="grp"
 assert EXPECTED_ICOSITETRADARY[1][50][0]=="wad"
 assert EXPECTED_ICOSITETRADARY[1][51][0]=="pak"
 assert EXPECTED_ICOSITETRADARY[1][52][0]=="zoo"
 assert EXPECTED_ICOSITETRADARY[1][53][0]=="arc"
 assert EXPECTED_ICOSITETRADARY[1][54][0]=="lha"
 assert EXPECTED_ICOSITETRADARY[1][55][0]=="arj"
 assert EXPECTED_ICOSITETRADARY[1][56][0]=="cab"
 assert EXPECTED_ICOSITETRADARY[1][57][0]=="rar"
 assert EXPECTED_ICOSITETRADARY[1][58][0]=="ar"
 assert EXPECTED_ICOSITETRADARY[1][59][0]=="cpio"
 assert EXPECTED_ICOSITETRADARY[1][60][0]=="tar"
 assert EXPECTED_ICOSITETRADARY[1][61][0]=="7z"
 assert EXPECTED_ICOSITETRADARY[1][62][0]=="zip"
 assert EXPECTED_ICOSITETRADARY[1][63][0]=="zlib"
 assert EXPECTED_ICOSITETRADARY[1][64][0]=="gzip"
 assert prim[42][22][7][0]=="k_count"
 assert prim[42][22][8][0]=="icositetradary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="icositridary_digit_count"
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
 assert EXPECTED_ICOSITETRADARY[1][65][0]=="xz"
 for row in EXPECTED_ICOSITETRADARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_ICOSITETRADARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_icositetradary_escape_prefix():
 rows=EXPECTED_ICOSITETRADARY[3];prim=EXPECTED_ICOSITETRADARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_icositetradary_escape_variants():
 sE=br(cM())
 assert sE["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==53
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_icositetradary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icositetradary_escape_comp():
 sE=br(cM())
 assert sE["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==136
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["icositetradary",
  "icositridary","icosididary","icosihenary","icosary","enneadecary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sE["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sE["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_icositetradary_escape_spectrum():
 sE=br(cM())
 assert sE["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_icositetradary_escape_eligible():
 sE=br(cM())
 assert sE["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_icositetradary_escape_elig_ids():
 pt=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pt+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pt)==EXPECTED_ELIGIBLE[0]
 assert len(set(pt))==len(pt);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pt);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icositetradary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pv=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pv==sorted(pv)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_icositetradary_escape_summary():
 sE=br(cM())
 assert sE["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_icositetradary_escape_bands():
 sE=br(cM())
 assert sE["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_icositetradary_escape_top_shares():
 ids=cM();assert mn(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_icositetradary_escape_top10():
 freq=ji(cM())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_icositetradary_escape_bottom10():
 freq=ji(cM())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_icositetradary_escape_dist():
 freq=ji(cM())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_icositetradary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rP(1)+gamma)<1e-9
 assert abs(rg(1)-math.pi**2/6)<1e-9;assert e1(5)=="00101"
 assert eX(5)=="01101";assert e5(4)=="101000"
 assert b2(1)==[0];assert b2(2)==[1]
 assert b2(3)==[0,0];assert b2(4)==[1,0]
 assert dS(0)==8
 assert bo(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0
  ,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0)
  ,0,0),[])
 assert bo(b"\x00","primary",64,b"\r\n")[0]==b"\\k00"
 assert bo(b"Hello","primary",64,b"\r\n")[0]==b"\\k30\\k45\\k4C"b"\\k4C\\k4F"
 assert bo(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\k00\\kAF"
 assert bo(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[
  0]==b"\\k0\\k1\\kA\\kAF"
 assert bo(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert aU(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aU(b"\\gB3\r\n","icositriesc",64,b"\r\n"
  ,[4])is None
 assert bo(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert aU(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aU(b"\\vBE\r\n","icosididesc",64,b"\r\n"
  ,[4])is None
 assert bo(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert aU(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aU(b"\\wC4\r\n","icosihenesc",64,b"\r\n"
  ,[4])is None
 assert bo(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert aU(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aU(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4
  ])is None
 assert bo(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert aU(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aU(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4
  ])is None
 assert bo(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert aU(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aU(b"\\oE4\r\n","octaesc",64,b"\r\n",[4]
  )is None
 assert bo(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert aU(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aU(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4
  ])is None
 assert bo(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert aU(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aU(b"\\hff\r\n","hexaesc",64,b"\r\n",[4]
  )is None
 assert bo(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert aU(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\p121\r\n","pentaesc",64,b"\r\n",[
  5])is None
 assert bo(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert aU(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\q144\r\n","tetraesc",64,b"\r\n",[
  5])is None
 assert bo(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aU(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\t169\r\n","triesc",64,b"\r\n",[5]
  )is None
 assert bo(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bo(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bo(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bo(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bo(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bo(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bo(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]\
  ==b"Hi&<>$'\\k3K\\k00"
 assert aU(b"\\k00\r\n","primary",64,b"\r\n",[4]
  )==b"\x00"
 assert aU(b"\\k30\\k45\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert aU(b"\\kAF\r\n","primary",64,b"\r\n",[4]
  )==b"\xff"
 assert aU(b"\\k0a\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0b\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0c\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0d\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0e\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0f\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0g\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0h\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0i\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0j\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0k\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0l\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0m\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0n\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\kB0\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\kNN\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\k0O\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"\\x00\r\n","primary",64,b"\r\n",[4]
  )is None
 assert aU(b"k00\r\n","primary",64,b"\r\n",[3])is None
 assert aU(b"\\k0\r\n","primary",64,b"\r\n",[3])is None
 assert aU(b"\\k0\\k1\\kA\\kAF\r\n","minimal",64
  ,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert aU(b"\\k00\r\n","minimal",64,b"\r\n",[4]
  )is None
 assert aU(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\d194\r\n","duoesc",64,b"\r\n",[5]
  )is None
 assert aU(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aU(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\9314\r\n","nonesc",64,b"\r\n",[5]
  )is None
 assert aU(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\8400\r\n","octesc",64,b"\r\n",[5]
  )is None
 assert aU(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\7514\r\n","septesc",64,b"\r\n",[5
  ])is None
 assert aU(b"\\t000000\\t100110\r\n","ternesc",
  64,b"\r\n",[16])==b"\x00\xff"
 assert aU(b"\\t100111\r\n","ternesc",64,b"\r\n"
  ,[8])is None
 assert bo(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aU(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bo(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aU(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aU(b"Hi&<>$'\\k3K\\k00\r\n","chrprint",
  64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert aU(b"\\k00 \r\n","primary",64,b"\r\n",[5
  ])is None
 assert aU(b"\\k00\t\r\n","primary",64,b"\r\n",[
  5])is None
 assert aU(b"\xff\\n00\r\n","primary",64,b"\r\n"
  ,[5])is None
 mW=bo(b"foob","check",64,b"\r\n")
 qQ=aU(mW[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in mW[3]])
 assert qQ[:4]==b"foob";assert len(qQ)==8
 single=bX(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icositetradary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icositetradary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("k_count",single["data_bytes"])
 assert single["fields"][8]==("icositetradary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("icositridary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=bX(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=bX(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qg=bX([f"x{i}"for i in range(70)])
 assert qg["chunks"]==1;assert qg["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"icositriesc"},{"alphabet_mode":"icosididesc"},{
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
  assert bX(seq,**kw)["decode_ok"]is True,kw
 assert hV(seq)["decode_ok"]is True
 assert ee(seq)["decode_ok"]is True
 assert h8(seq)["decode_ok"]is True
 assert me(seq)["decode_ok"]is True
 assert l9(seq)["decode_ok"]is True;assert r9(seq)["decode_ok"]is True
 assert pF(seq)["decode_ok"]is True;assert nx(seq)["decode_ok"]is True
 assert od(seq)["decode_ok"]is True;assert qK(seq)["decode_ok"]is True
 assert iN(seq)["decode_ok"]is True;assert rp(seq)["decode_ok"]is True
 assert iI(seq)["decode_ok"]is True
 assert iI(seq)["decode_ok"]is True
 assert iK(seq)["decode_ok"]is True;assert rl(seq)["decode_ok"]is True
 assert qJ(seq)["decode_ok"]is True;assert pp(seq)["decode_ok"]is True
 assert pq(seq)["decode_ok"]is True;assert px(seq)["decode_ok"]is True
 assert qP(seq)["decode_ok"]is True;assert rA(seq)["decode_ok"]is True
 assert m6(seq)["decode_ok"]is True
 assert jP(seq)["decode_ok"]is True;assert rq(seq)["decode_ok"]is True
 assert oR(seq)["decode_ok"]is True;assert nw(seq)["decode_ok"]is True
 assert tc(seq)["decode_ok"]is True;assert kE(seq)["decode_ok"]is True
 assert qp(seq)["decode_ok"]is True;assert lK(seq)["decode_ok"]is True
 assert nR(seq)["decode_ok"]is True;assert ql(seq)["decode_ok"]is True
 assert nS(seq)["decode_ok"]is True;assert qn(seq)["decode_ok"]is True
 assert jU(seq)["decode_ok"]is True;assert qi(seq)["decode_ok"]is True
 assert oT(seq)["decode_ok"]is True
 assert iV(seq)["decode_ok"]is True
 assert hn(seq)["decode_ok"]is True
 assert nV(seq)["decode_ok"]is True;assert rz(seq)["decode_ok"]is True
 assert fG(seq)==rz(seq)["total"];empty=br([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["icositetradary"][3]==()
 qT=br(["a"]*20);assert qT["eligible"][0]==1
 assert qT["plugin"][0]==0.0;assert qT["primary"]>0.0
 n2=["a","b","a","c","a","b"];mixed=br(n2)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sA(seq)["decode_ok"]is True
 assert jk(seq)["decode_ok"]is True
 assert oA(seq)["decode_ok"]is True;assert oh(seq)["decode_ok"]is True
 assert kW(seq)["decode_ok"]is True;assert qo(seq)["decode_ok"]is True
def test_analyze_results_identifier_icositetradary_escape_first_last():
 ids=cM();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert i3()==EXPECTED_DOC_ANCHORS
 assert dZ()==EXPECTED_DOC_OCCURRENCES
