"""Static parity contract (#9374): scripts/analyze_results.py identifier-octaicosary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_octaicosary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_octaicosary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_OCTAICOSARY,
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
def cX():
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
def jz(ids):
 return Counter(ids)
def he(ids,target):
 return sorted(x for x,f in jz(ids).items()if f==target)
def oi(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sF(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sR(vals):
 if not vals:
  return 0.0
 mu=sF(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sF(vals)),r12(oi(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dF(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def r6(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def rx(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sK(freqs,n=None,v=None,js=None,n3=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if n3 is None:
  n3=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,n3):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=r6(big_a+1)-sum(((f+a)/big_a)*r6(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sB=rows[0]if rows else None
 for r in rows:
  if sB is None or r["w"]>sB["w"]:
   sB=r
 return{"rows":rows,"primary":primary,"map":sB,"n":n,"v":v}
iw=0.5772156649015328606
def dt(k):
 qg=sum(1/j for j in range(1,k));psi_k= -iw+qg
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 ql=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*ql
def dx(freq):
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
def ee(ids):
 freq=jz(ids);n,v=len(ids),len(freq)
 lg=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jY=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in lg],[(label,0.0)for label in
   jY],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dF(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sO=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dt(f))for f in freq.
  values())
 pT=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pT*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qz=0.0
  for ident,f in freq.items():
   sZ=dict(freq);sZ[ident]-=1;qz+=(f/n)*dF(sZ)
  nU=n*h-(n-1)*qz
 else:
  nU=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sf=[("miller_madow",h+corr),("panzeri_treves",sO),(
  "grassberger",grassberger),("hausser_strimmer",dx(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nU)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 s7=sum(1 for f in freq.values()if f>10)
 r3=sum(1 for f in freq.values()if 2<=f<=10)
 kW=(s7+r3/theta if theta>0 else float(v))
 if pT>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pT*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pT+v1/pT*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jC=(v/pT if pT>0 else float(v))
 rg=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",kW),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jC),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sf,rg,sd_b
def hF(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=r6(big_a+1)-sum(((f+beta)/big_a)*r6(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gE(freqs,s0):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or s0>=1:
  return 0.0
 return-sum((1-s0)*(f/n)*math.log((1-s0)*(f/n))for f in freqs)
def tq(freqs,s0,split):
 base=gE(freqs,s0)
 if s0>0 and split>0:
  return base+s0*math.log(split/s0)
 return base
def mN(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);s0=v1/(n+v1)if n+v1>0 else 0.0
 return(gE(freqs,s0),tq(freqs,s0,v1),s0)
def li(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def ji(ps,qs):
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
def kn_qs(freqs,p1=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=p1*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-p1,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gl(freq):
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
 _,_,_,_,c1,c2,c3=gl(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lR(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return li(qs),li(qms),lam
def hS(freq):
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
def lQ(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(li(jm_qs(freqs)),hS(freq))
def qn(freq,oS=5,p1=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>oS for f in freqs];r4=n if n_q is None else n_q
 qs=[(f-p1)/r4 if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);s0=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  tc=sum(u for u,s in zip(lower,seen)if not s)
  alpha=s0/tc if tc else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":li(qs),"alpha":alpha,"r":s0,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hR(freq):
 raw=qn(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,oS=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>oS for f in freqs];r4=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/r4 if s and r4 else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":li(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mt(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def ft(freq,kmax=10,rD=False,use_z=True,j9=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qS=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qS):
  q=qS[idx-1]if idx else 0;t=(qS[idx+1]if idx+1<len(qS)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qS if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if j9 is not None:
  b=j9;a=sF([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rD else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sF(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oH(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def ta(freq,kmax=10,rD=False,use_z=True,j9=None,
 s0=None,p1="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=ft(freq,kmax=kmax,rD=
  rD,use_z=use_z,j9=j9)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if s0 is None else s0
 def qd(k):
  if p1=="none":
   return float(k)
  if p1=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oH(k,b)
 fstars=[qd(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":li(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def j6(freq):
 raw=ta(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dA(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hP(tr):
 items=sorted(tr.items())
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
def bZ(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def ik(freq):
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
def er(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hP(freq);h_bits=dF(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fV(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def ne(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lX(seq):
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
def sx(seq,mM=None):
 parse=lX(seq);v=(len(set(seq))if mM is None else mM)
 literal=ne(max(v,1))
 bits=sum(ne(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=ne(max(parse["dict_size"],1))
 return parse,float(bits)
def sy(seq):
 n=len(seq);freq=jz(seq)
 h_bits=(dF(freq)/math.log(2)if n else 0.0);parse,bits=sx(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def mC(x):
 return(1,x)if isinstance(x,str)else(0,x)
def j4(seq):
 sent="__sentinel__";sT=set(seq)
 while sent in sT:
  sent+="_"
 return sent
def iq(ranks):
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
def ck(ranks):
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
def mf(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def s6(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def b0(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pM(seq,gu="first",qM=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=mC)
 if gu=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=ck([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=j4(seq);ext=seq+[sent]
  if gu=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=iq([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=s6(last)
 if qM is not None:
  h4=list(qM)
 elif sent is not None:
  h4=[sent]+alphabet
 else:
  h4=alphabet
 mtf=mf(last,h4)
 h_mtf_bits=b0(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=b0(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 nk=[];idx=primary_index
 for _ in range(m):
  nk.append(last[idx]);idx=lf[idx]
 sY=nk[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sY==ext,}
def q2(seq,oh=2,method="C",mJ=True,qK=None):
 seq=list(seq);n=len(seq);tm=len(set(seq))
 tn=(tm if qK is None else qK)
 contexts={o:{}for o in range(oh+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jS=None
  for order in range(oh,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rZ=contexts[order].get(ctx)
   if not rZ:
    escape_counts[order]+=1
    continue
   total=sum(rZ.values());distinct=len(rZ);c=rZ.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jS=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jS is None:
   jS= -1;prob*=(1/tn if tn>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jS)
  if mJ or jS<0:
   top=oh
  else:
   top=jS
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rZ=contexts[order].setdefault(ctx,Counter());rZ[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def n4(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pW(seq,og=2,alpha=0.5,prior=0.5,kQ=None):
 seq=list(seq);n=len(seq);tm=len(set(seq))
 tl=(tm if kQ is None else kQ);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sJ(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(og,t)+1)]
  for ctx in path:
   sJ(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*tl)if tl>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jZ=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if tl>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*tl))
  nh=None;ng=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==og:
    new_pw=node["log_pe"]
   else:
    if nh is not None:
     node["sum_child"]+=(ng-nh)
    new_pw=n4(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;nh,ng=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jZ;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qP(node,depth,og=2,prior=0.5):
 if depth==og:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jW(seq,tie="min_repr",k6="overlap",oS=2,cap=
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
  if k6=="nonoverlap":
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
  if best<oS:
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
def f3(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return f3(a,rules)+f3(b,rules)
def fp(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jW(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*ne(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def p3(seq,alpha0=0.5,oS=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def om(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[om(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  cl=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=oS and(not guard or cl>st["tc"][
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
def ox(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def g0(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pn(freq,m,alloc="primary"):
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
def oz(seq,m=None,alloc="primary",e8="asc",sj=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=jz(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if e8=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=g0(freq)
 q=pn(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oo=(list(range(n))if sj else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oo:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;r8=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*r8+math.log2(x_final)
 else:
  total_bits=float(8*(r8+flush))
 stack=list(emitted);dstate=x_final;decoded=[];rp=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   rp[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=rp[slot]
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
 p9=list(reversed(seq))if sj else list(seq)
 decode_ok=bool(ok and decoded==p9)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":r8,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":r8-len
  (stack),"decoded":decoded}
def g1(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def oQ(seq,table_l=None,alloc="primary",e8="asc",
 sj=False,end_state=None,io=None,spread=2654435761):
 seq=list(seq);freq=jz(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if e8=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=g0(freq)
 q=pn(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=g1(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 oo=(list(range(n))if sj else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oo:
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
 initial=cur;r8=sum(nb_by_pos)
 if io is None:
  io=r_bits
 total_bits=float(io+r8)if n else 0.0;stack=list(emitted)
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
 p9=list(reversed(seq))if sj else list(seq)
 decode_ok=bool(ok and decoded==p9 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":r8,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":r8 if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gc(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gb(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gc(m)
 return q+1+(b-1 if rem<cutoff else b)
def ep(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gc(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def gq(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return g0(freq)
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
def jB(ids,oy="freq_desc",si=None,unary="zeros_one"):
 ids=list(ids);freq=jz(ids);order=gq(ids,freq,oy)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if si is not None:
  m_star=si
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gb(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gb(r,m_star)for r in occ_ranks]
 codewords={x:ep(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gc(m_star);ok=True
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
def em(v):
 return 2*(v.bit_length()-1)+1
def el(v):
 fl=v.bit_length()-1
 return em(fl+1)+fl
def en(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def f7(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fh(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fd(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fh(fl+1)+suffix
def fm(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cm(v):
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
def fw(v):
 return"0"*(v-1)+"1"
iv=(("delta",fd,el),("gamma",
 fh,em),("omega",fm,en)
 ,("fibonacci",cm,f7),("unary",fw,
 lambda v:v))
def fH(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fG(bits,pos):
 head,pos=fH(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fI(bits,pos):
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
ez={"delta":fG,"gamma":fH,"omega":
 fI}
def ld(ids,oy="freq_desc",offset=0):
 ids=list(ids);freq=jz(ids);order=gq(ids,freq,oy)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in iv:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=ez[label](bits,pos)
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
def mo(freq,limit=10,nV=False,rt=False,
 fi=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else ne(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=g0(freq);rank={x:i for i,x in enumerate(asc)}
 def td(x):
  return-rank[x]if rt else rank[x]
 te=[(freq[x],0,td(x),x)for x in asc]
 te.sort(key=lambda t:(t[0],t[1],t[2]))
 if fi:
  queue=sorted(te,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(te)
 for _level in range(used,1,-1):
  qX=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qX.append((a[0]+b[0],1,len(qX),(a,b)))
  merged=te+qX
  merged.sort(key=lambda t:(t[0],-t[1]if nV else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sQ(ids,limit=10,**kw):
 ids=list(ids);freq=jz(ids)
 lengths,feasible,used=mo(freq,limit,**kw);codewords={}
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
pa="\uffffNYT"
def pm(counts,distinct,mh,jG,gg):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gg is not None:
   weight=counts.get(x,0)+(gg or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jG:
  heap.append((mh,0,pa,len(distinct),("leaf",pa)))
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
def kr(seq,bitstring,distinct,width,lO,mh,
 ms,gg):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  so=(ms or gg is not None or len(counts)<v)
  root,_paths,rN=pm(counts,distinct,mh,so,
   gg)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pa:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(lO):
    return False,pos,len(bitstring)-pos
   symbol=lO[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rP(seq,mh=1.0,ms=False,jH="id_asc",
 kf=False,gD=False,gg=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kf:
  width=ne(v+1)
 else:
  width=ne(v)
 if jH=="first":
  lO=[]
  for x in seq:
   if x not in lO:
    lO.append(x)
 else:
  lO=list(distinct)
 qk={x:i for i,x in enumerate(lO)};counts={};rows=[];m9=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  j0=x in counts;hA=counts.get(x,0)
  if gD:
   counts[x]=hA+1
  so=(ms or gg is not None or len(counts)<v)
  _root,paths,rN=pm(counts,distinct,mh,so,
   gg)
  if j0:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gg is not None or j0 or gD:
   code=paths[x]
   if j0:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qR=paths[pa];fixed=format(qk[x],"b").zfill(width)if width else""
   code=qR+fixed;split[0]+=len(qR);split[1]+=width
  if not j0:
   first_bits[x]=len(code)
  cum+=len(code);m9.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,j0,hA,code,len(code),cum))
  if not gD:
   counts[x]=hA+1
 bitstring="".join(m9)
 gf=(ms or gg is not None or len(counts)<v)
 _root,final_paths,final_depths=pm(counts,distinct,mh,
  gf,gg)
 if gD:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=kr(seq,bitstring,distinct,width,
   lO,mh,ms,gg)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fW(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=ne(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;sm=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pa,v,nyt))
  sm(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pQ=c1 or c2
   if pQ:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pQ))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def kG(seq,i,window,max_len,overlap,kc):
 n=len(seq);pK,best_d=0,0;sD=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sD if overlap else min(sD,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pK or(kc and ell==pK and ell>0):
   pK,best_d=ell,d
   if pK==sD and not kc:
    break
 return pK,best_d
def ob(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kc=False,hT=True,mc=True,gj=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=ne(v)if v>1 else 0;lV=(1 if hT else 0)+width
 nq=ne(window)if window>1 else 0
 qp=ne(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,rM=kG(seq,i+1,window,max_len,overlap,kc
    )
   if p6>=ell+1:
    hH=True
  if hH:
   charge=lV;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mc else 0)+nq+qp);cum+=charge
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
def gU(seq,order):
 freq=jz(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return g0(freq)
def l5(codes,initial,offset=0,cap=None,pO=None,md=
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
  out.extend(cur);skip=(md is not None and len(prev)>=md)
  if not skip:
   if cap is not None and pO=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pO=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qG(seq,order="sorted",offset=0,cap=None,pO=None,
 md=None,mO="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gU(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if md is not None and len(w)>=md:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pO=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pO=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rO,sI in raw:
  if mO=="fixed_final":
   width=ne(max(2,final_size))
  elif mO=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,ne(vv))
  elif mO=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,ne(sI+1))
  else:
   width=max(1,ne(sI))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sI),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sI))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=l5([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pO=pO,md=md)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bS(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);mK=limit if feasible else ne(m)
 order={x:i for i,x in enumerate(alphabet)}
 te=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(te)
 for _level in range(mK,1,-1):
  qX=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qX.append((a[0]+b[0],1,len(qX),(a,b)))
  queue=sorted(te+qX,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def kx(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hE(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kc=False,header_mode="primary",jl=4,qI=15,
 qc=False,lB=False,pP=False,hV=False,
 cP=None):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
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
 if pP:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bS(freq,alphabet,qI)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=kx(lengths,alphabet)
  qx={x:codes[x]for x in ll_alphabet if x in codes}
  lc={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qc:
   w_ll=ne(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bS(ll_freq,ll_alphabet,qI)
  if lB:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bS(dist_freq,dist_alphabet,qI)
  qx=kx(ll_lengths,ll_alphabet)
  lc=kx(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pP:
  header=3+jl*len(alphabet)
 else:
  lW=(len(ll_alphabet)if cP is None else
   cP)
  header=(3+jl*lW+jl*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kR=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kR.append(qx[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kR.append(qx[("len",ell)])
   kR.append(lc[arg])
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
 kR.append(qx[("eob",)]);bits="".join(kR)
 rev_ll={c:x for x,c in qx.items()}
 rc={c:x for x,c in lc.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in rc),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in rc:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=rc[hit_d]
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
def dN(seq,pos,f8,mode):
 if mode=="single":
  return 0
 if f8:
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
  if f8:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def b7(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jb(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,kc=False,hz="primary",oD=4,jl=4
 ,header_mode="primary",qI=15,hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hy=[];sP=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sP.append((start,arg))
  else:
   oK=sP[0][0]if sP else start
   hy.append((oK,list(sP),ell,arg));sP=[]
 if sP:
  hy.append((sP[0][0],list(sP),0,0))
 n_ctx=b7(hz);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};f8=True
 for _start,lits,_ell,_d in hy:
  for pos1,sym in lits:
   ctx=dN(seq,pos1-1,f8,hz);f8=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bS(lit_freq[c],distinct,64 if qI is
  None else qI)for c in range(n_ctx)]
 nZ=[kx(lit_lengths[c],distinct)for c in range(n_ctx)]
 nj=sorted({(len(lits),ell)for _s,lits,ell,_d in hy})
 cmd_alphabet=nj+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hy:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bS(cmd_freq,cmd_alphabet,64 if qI is
  None else qI)
 ni=kx(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(oD)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*oD;explicit=0;hw=[]
 for _s,_lits,ell,d in hy:
  if not ell:
   hw.append(None)
   continue
  if oD and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;hw.append(sym)
  if oD:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oD]
 dist_lengths=bS(dist_freq,dist_alphabet,64 if qI
  is None else qI)
 lc=kx(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jl*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kR=[]
 for idx,(start,lits,ell,d)in enumerate(hy,1):
  pair=(len(lits),ell);rX=cmd_lengths[pair];kR.append(ni[pair])
  qv=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   qv.append(ln);kR.append(nZ[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  p2=0
  if ell:
   sym_d=hw[idx-1];p2=dist_lengths[sym_d]
   kR.append(lc[sym_d]);k5=start+len(lits)
   for j in range(ell):
    allocated[k5-1+j]+=(rX+p2)/ell
    covered_counts[seq[k5-1+j]]+=1
  charge=rX+sum(qv)+p2;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rX,
   p2,tuple(qv),sum(qv),charge,payload))
  hB=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);hB+=seq[cs-1:cs-1+ell]
  for x in set(hB):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kR.append(ni[("eob",)]);bits="".join(kR)
 s1={c:x for x,c in ni.items()}
 s3=[{c:x for x,c in codes.items()}for codes in nZ]
 rc={c:x for x,c in lc.items()}
 sC=max((len(c)for c in s1),default=0)
 sE=[max((len(c)for c in rev),default=0)for rev in s3]
 qJ=max((len(c)for c in rc),default=0)
 def q7(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pZ=[];cJ=True
 while True:
  sym,pos2=q7(s1,pos,sC)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hz=="single":
    ctx=0
   elif cJ:
    base=0;ctx=(2*base+(len(decoded)%2)if hz=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hz=="primary":
     ctx=base
    elif hz=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cJ=False;lit,pos2=q7(s3[ctx],pos,sE[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=q7(rc,pos,qJ)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pZ):
     ok=False
     break
    d=pZ[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if oD:
    pZ=[d]+[x for x in pZ if x!=d];pZ=pZ[:oD]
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
def kz(tr,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 th=sum(tr.get(x,0)for x in alphabet)
 if rest<=0 or th<=0:
  return q
 raw={x:rest*tr.get(x,0)/th for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tr.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def o9(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,kc=False,oD=3,fse_l=4096,hU="fse",
 jl=4,header_mode="primary",qI=15,hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rm=[];sP=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sP.append((start,arg))
  else:
   oM=sP[0][0]if sP else start
   rm.append((oM,list(sP),ell,arg));sP=[]
 if sP:
  rm.append((sP[0][0],list(sP),0,0))
 gh=[];jK=[]
 for _s,lits,_ell,_d in rm:
  for pos1,sym in lits:
   gh.append(pos1);jK.append(sym)
 lit_n=len(jK);lit_freq=Counter(jK);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kz(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,64 if qI is
   None else qI)
  for pos1,sym in zip(gh,jK):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jA=list(jK);fse_ok=True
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
   x=jK[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gh[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jA=[]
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
   jA.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jA==jK and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in rm})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in rm);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in rm if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in rm if ell);ring=[]
 ring_hits=[0]*oD;explicit=0;repeat_n=0;mw=[]
 for _s,_lits,ell,d in rm:
  if not ell:
   mw.append(None)
   continue
  if oD and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  mw.append(sym)
  if oD:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oD]
 mm={s for s in mw if s}
 of_alphabet=([("R",k+1)for k in range(oD)if("R",k+1)in mm
  ]+sorted((s for s in mm if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in mw if s)
 limit=64 if qI is None else qI
 ll_lengths=bS(ll_freq,ll_alphabet,limit)
 ml_lengths=bS(ml_freq,ml_alphabet,limit)
 of_lengths=bS(of_freq,of_alphabet,limit)
 qx=kx(ll_lengths,ll_alphabet)
 qL=kx(ml_lengths,ml_alphabet)
 qU=kx(of_lengths,of_alphabet)
 cM=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jl*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cM)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 rk=0;k8=0;kR=[];jr=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(rm,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=mw[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jr
  if ell:
   k5=start+ll
   for j in range(ell):
    allocated[k5-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[k5-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;k8+=charge
  rk+=ll_len+ml_len+of_len;kR.append(qx[ll])
  if ell:
   kR.append(qL[ell]);kR.append(qU[of_sym])
  k3=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,k3,lit_nb,ll_len,ml_len,
   of_len,charge,k8))
  hB=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hB+=seq[cs-1:cs-1+ell]
  for x in set(hB):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];rk+=eob_len;kR.append(qx[("eob",)])
 bits="".join(kR);payload=lit_bits+rk
 rev_ll={c:x for x,c in qx.items()};rev_ml={c:x for x,c in qL.items()}
 rev_of={c:x for x,c in qU.items()}
 def q7(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];n1=list(jA);pos=0;ok=fse_ok;pZ=[]
 while ok:
  sym,pos2=q7(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(n1):
   ok=False
   break
  decoded.extend(n1[:ll]);n1=n1[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=q7(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=q7(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pZ):
    ok=False
    break
   d=pZ[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if oD:
   pZ=[d]+[x for x in pZ if x!=d];pZ=pZ[:oD]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not n1 and pos==rk==len(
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
def qA(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,kc=False,h6=16,hU="fixed",mF=
 8,header_mode="primary",hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 width_v=max(1,ne(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rm=[];sP=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sP.append((start,arg))
  else:
   oM=sP[0][0]if sP else start
   rm.append((oM,list(sP),ell,arg));sP=[]
 if sP:
  rm.append((sP[0][0],list(sP),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in rm for _p,sym in lits)
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nF(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k8=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(rm,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*nF(ll);ml_ext=8*nF(ell-4)if ell else 0
  qV=h6 if ell else 0
  charge=(mF+ll_ext+ml_ext+qV+lit_bits);k8+=charge
  split["token"]+=mF;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qV;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   k5=start+ll;per=(mF+ll_ext+ml_ext+qV)/ell
   for j in range(ell):
    allocated[k5-1+j]+=per;covered_counts[seq[k5-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mF,lit_bits,ll_ext,ml_ext,
   qV,charge,k8))
  hB=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hB+=seq[cs-1:cs-1+ell]
  for x in set(hB):
   covering_counts[x]+=1
 payload=k8;decoded=[]
 n1=[sym for _s,lits,_e,_d in rm for _p,sym in lits];ok=True
 for _start,lits,ell,d in rm:
  ll=len(lits)
  if ll>len(n1):
   ok=False
   break
  decoded.extend(n1[:ll]);n1=n1[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not n1)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def ka(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,kc=False,nl="cheapest",hU="fixed",
 gn="primary",ru="primary",hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 width_v=max(1,ne(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ny=[];sP=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sP.append((start,arg))
  else:
   if sP:
    ny.append((sP[0][0],list(sP),0,0));sP=[]
   ny.append((start,[],ell,arg))
 if sP:
  ny.append((sP[0][0],list(sP),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in ny for _p,sym in lits)
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oP(ll):
  if ru=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jg(ell,d):
  if nl=="copy2":
   return 24,"copy_2"
  if nl=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gn!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k8=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(ny,1):
  if lits:
   ll=len(lits);tag=8*oP(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;k8+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    k8))
   hB=[sym for _p,sym in lits]
  else:
   charge,label=jg(ell,d);k8+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,k8))
   hB=seq[start-1:start-1+ell]
  for x in set(hB):
   covering_counts[x]+=1
 payload=k8;decoded=[]
 n1=[sym for _s,lits,_e,_d in ny for _p,sym in lits];ok=True
 for _start,lits,ell,d in ny:
  ll=len(lits)
  if ll>len(n1):
   ok=False
   break
  decoded.extend(n1[:ll]);n1=n1[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not n1)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qF(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,kc=False,nl="cheapest",hU="fixed",
 header_mode="primary",ru="primary",hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 width_v=max(1,ne(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ny=[];sP=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sP.append((start,arg))
  else:
   if sP:
    ny.append((sP[0][0],list(sP),0,0));sP=[]
   ny.append((start,[],ell,arg))
 if sP:
  ny.append((sP[0][0],list(sP),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in ny for _p,sym in lits)
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oP(ll):
  if ru=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jg(ell,d):
  if nl=="medium":
   return 24,"medium_copy"
  if nl=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lI=0
 if header_mode!="excluded":
  lI=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k8=0
 split={"header":lI//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lI//2}
 for idx,(start,lits,ell,d)in enumerate(ny,1):
  if lits:
   ll=len(lits);tag=8*oP(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;k8+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    k8))
   hB=[sym for _p,sym in lits]
  else:
   charge,label=jg(ell,d);k8+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,k8))
   hB=seq[start-1:start-1+ell]
  for x in set(hB):
   covering_counts[x]+=1
 payload=k8;decoded=[]
 n1=[sym for _s,lits,_e,_d in ny for _p,sym in lits];ok=True
 for _start,lits,ell,d in ny:
  ll=len(lits)
  if ll>len(n1):
   ok=False
   break
  decoded.extend(n1[:ll]);n1=n1[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lI+payload;ok=bool(ok and decoded==seq and not n1)
 return{"total":total,"header":lI,"preamble":lI,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def n8(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,kc=False,q8=4,hU="fixed",header_mode=
 "primary",hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 width_v=max(1,ne(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lH=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k8=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];oC= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;hB=[arg]
  else:
   d=arg;qr=ne(ell)
   if q8>0 and d in ring:
    oC=ring.index(d);charge=4+qr;split["rep_match"]+=charge
   else:
    oC= -1;charge=20+qr;split["explicit_match"]+=charge
   if q8>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[q8:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   hB=seq[start-1:start-1+ell]
  k8+=charge
  elements.append((idx,kind,start,ell,d,oC,charge,k8))
  for x in set(hB):
   covering_counts[x]+=1
 payload=k8;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lH+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lH,"preamble":lH,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qD(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,kc=False,s4=32,hU="fixed",header_mode=
 "primary",oS=8,hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 width_v=max(1,ne(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hV:
   raw.append(("literal",i));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<s4):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k8=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;ib=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+ib;split["control"]+=8;split["literal_payload"]+=ib
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   hB=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,k8+charge))
  else:
   _k,start,d,ell=item
   if ell<=oS:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hB=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,k8+charge))
  k8+=charge
  for x in set(hB):
   covering_counts[x]+=1
 payload=k8;decoded=[];ok=True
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
def n7(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,kc=False,block=8,hU="fixed",header_mode=
 "primary",match_charge=16,hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 width_v=max(1,ne(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hV:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sp=len(raw)
 blocks=(sp+block-1)//block if sp else 0;full_blocks=sp//block
 partial_items=sp%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();k8=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  i9=block if idx<=full_blocks*block else partial_items
  mb=8.0/i9 if i9 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mb
   allocated[start]+=charge;hB=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mb;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hB=seq[start:start+ell]
  k8+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),k8 if k8!=int(k8)else int(
   k8)))
  for x in set(hB):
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
def oa(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,kc=False,block=8,hU="fixed",header_mode=
 "primary",match_charge=16,hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 width_v=max(1,ne(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hV:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kG(seq,i,window,max_len,overlap,kc)
  hH=ell<min_match
  if lazy and not hH and i+1<n:
   p6,_dn=kG(seq,i+1,window,max_len,overlap,kc)
   if p6>=ell+1:
    hH=True
  if hH:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sp=len(raw)
 blocks=(sp+block-1)//block if sp else 0;full_blocks=sp//block
 partial_items=sp%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();k8=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  i9=block if idx<=full_blocks*block else partial_items
  mb=8.0/i9 if i9 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mb
   allocated[start]+=charge;hB=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mb;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hB=seq[start:start+ell]
  k8+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),k8 if k8!=int(k8)else int(
   k8)))
  for x in set(hB):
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
def gT(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def l0(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,kc=False,block=8,hU="fixed",header_mode=
 "primary",match_charge=16,hV=False,cN=None):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 width_v=max(1,ne(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hV:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cN if cN else gT(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=kG(chunk,i,eff_w,cap,overlap,kc);hH=ell<min_match
   if lazy and not hH and i+1<len(chunk):
    lb2=cN if cN else gT(i+1)
    p6,_dn=kG(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,kc)
    if p6>=ell+1:
     hH=True
   if hH:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hU=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 eu=[0]*len(chunks)
 for item in raw:
  eu[item[0]]+=1
 blocks=sum((c+block-1)//block for c in eu)
 full_blocks=sum(c//block for c in eu)
 partial_blocks=sum(1 for c in eu if c%block)
 partial_items=eu[-1]%block if eu else 0;pS=Counter()
 ja=[];lP=[]
 for item in raw:
  ci=item[0];ic=pS[ci];pS[ci]+=1;bi=ic//block
  lP.append((ci,bi))
 i8=Counter(lP);block_starts=[];j1=set()
 for item,key in zip(raw,lP):
  if key not in j1:
   j1.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k8=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 fo=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mb=8.0/i8[lP[idx-1]]
  hO=(16.0/eu[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mb+hO;allocated[start]+=charge
   hB=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mb+hO
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hB=seq[start:start+ell]
  fo[ci]+=base;k8+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),k8 if k8!=int(k8)else
   int(k8)))
  for x in set(hB):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rS=(eu[ci]+block-1)//block
  fo[ci]+=8*rS+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),eu[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),fo[ci])for ci in range(len(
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
def mY(of,ring,jX):
 if jX and of in ring:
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
 if jX:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qH(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,kc=False,jX=True,hU=
 "huffman",header_mode="primary",lt=0,hV=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 qk={x:i for i,x in enumerate(distinct)}
 width_v=max(1,ne(v))if v>1 else 1
 kT=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kT):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hV:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qk[block[i]],None
     ))
    i+=1
    continue
   ell,d=kG(block,i,window,max_len,overlap,kc)
   hH=ell<min_match
   if lazy and not hH and i+1<len(block):
    p6,_dn=kG(block,i+1,window,max_len,overlap,kc)
    if p6>=ell+1:
     hH=True
   if hH:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qk[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mY(d,ring,jX);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 et=[0]*len(kT)
 for item in raw:
  et[item[0]]+=1
 hZ=[];fj=[];block_headers=[]
 for bi in range(len(kT)):
  items=[r for r in raw if r[0]==bi];oe=Counter(r[9]for r in items)
  qt=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hP(oe);ll,_,_=hP(qt)
  hZ.append(ml);fj.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   oe)+4*len(qt))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k8=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fn=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hU=="fixed":
   od=width_v
  else:
   od=hZ[bi][sym]
  jI=fj[bi][ls]if ls is not None else 0
  lr=extra+(lt if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=od;split["length_tree"]+=jI
  split["extra_offset"]+=lr;i4=od+jI+lr
  element_bases.append(i4)
  hO=(block_headers[bi]/et[bi]if et[
   bi]else 0.0)
  charge=i4+hO
  if kind=="literal":
   allocated[start]+=charge;hB=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hB=seq[start:start+ell]
  fn[bi]+=i4;k8+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),k8 if k8!=int(
   k8)else int(k8)))
  for x in set(hB):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kT):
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
     if jX:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jX:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),et[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fn[bi])for bi in range(len(
  kT)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kT),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hZ),"length_distinct":sum(
  len(x)for x in fj),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def b8(s5):
 bits=bin(s5+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kU(seq,block_size=4096,ti=True,tj=True,tk=True
 ,fq=False,group_size=50,header_mode="primary",jv=
 False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq))
 kT=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sG=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hN=0;k8=0.0;decoded=[];ok=True
 for bi,block in enumerate(kT):
  base=bi*block_size;fa=g0(set(block));sent=j4(block)
  if fq:
   alphabet=[sent]+fa
  else:
   alphabet=fa+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if ti:
   ext=block+[sent];order=ck([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   jh=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   jh=[base+j for j in range(len(block))]
  if tj:
   mtf=mf(last,alphabet)
  else:
   mtf=[]
  sG.extend(mtf)
  ed=([ln for val,ln in s6(mtf)if val==0]if tj
   else[])
  zero_runs.extend(ed);coded=[]
  if tj:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tk:
     s5=1
     while j+s5<len(mtf)and mtf[j+s5]==0:
      s5+=1
     cover=tuple(range(j,j+s5))
     for sym in b8(s5):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=s5
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;je=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;je=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if jv:
   width=max(1,ne(je))if je>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    je)}
   mD=0
  else:
   lengths=bS(freq,list(range(je)),20);mD=5
   q3=lengths[0]
   for sym in range(je):
    mD+=1+2*abs(lengths[sym]-q3);q3=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(je))
  groups= -(-len(coded)//group_size);hN+=groups;gs=3+15+groups
  jD=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  k4=sum(lengths[sym]for sym,_k,_c in coded)
  qW=(jD+gs+mD);block_headers.append(jD)
  block_overheads.append(qW);split["block_header"]+=jD
  split["selector"]+=gs;split["table_header"]+=mD
  split["coded"]+=k4
  per_block.append((bi,len(block),a_size,primary_index,len(
   ed),len(coded),groups,qW+k4))
  spread=(qW+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qW/len(coded);k8+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),k8 if k8!=int(k8)else
    int(k8)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oF=set()
   for j in cover:
    pos=jh[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oF.add(seq[pos])
   for x in oF:
    covering_counts[x]+=1
  if tj:
   for j,v in enumerate(mtf):
    if v==0 and jh[j]is not None:
     covered_counts[seq[jh[j]]]+=1
  te=[sym for sym,_k,_c in coded]
  if jv:
   bitstr="".join(format(sym,"b").zfill(width)for sym in te)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=kx(lengths,list(range(je)))
   bitstr="".join(codes[sym]for sym in te)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=te or consumed!=k4:
   ok=False
  if tj:
   sH=[];sP=[]
   for sym in got:
    if sym==eob:
     break
    if tk and sym in(0,1):
     sP.append(sym)
     continue
    if sP:
     s5=sum((d+1)*(1<<k)for k,d in enumerate(sP))
     sH.extend([0]*s5);sP=[]
    sH.append(0 if sym==0 else sym-1)
   if sP:
    s5=sum((d+1)*(1<<k)for k,d in enumerate(sP))
    sH.extend([0]*s5)
   lst=list(alphabet);qo=[]
   for idx in sH:
    x=lst[idx];qo.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qo=[alphabet[sym]for sym in got if sym!=eob]
  if ti:
   starts={}
   for pos,x in enumerate(sorted(qo,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qo:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   nk=[];idx=primary_index
   for _ in range(len(qo)):
    nk.append(qo[idx]);idx=lf[idx]
   sY=nk[::-1];na=sY[:-1]
   if sY!=ext:
    ok=False
  else:
   na=qo
  if na!=block:
   ok=False
  decoded.extend(na)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kT),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sG,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hN,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def eb(value):
 return 8*(-(-max(1,value.bit_length())//7))
def ts(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kc=False,q8=4,dq=
 False,c5=True,kZ="choice",container_mode=
 "primary",gi=2):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 wlit=max(1,ne(v))if v else 0
 k1=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;k8=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(k1):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=kG(chunk,i,window,max_len,overlap,kc)
   hH=ell<min_match
   if lazy and not hH and i+1<m:
    p6,_dn=kG(chunk,i+1,window,max_len,overlap,kc)
    if p6>=ell+1:
     hH=True
   if hH:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mF=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=gi+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qr=ne(ell)
    if q8>0 and arg in ring:
     slot=ring.index(arg);charge=4+qr;tkind="rep_match"
    else:
     slot= -1;charge=20+qr;tkind="explicit_match"
    if q8>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[q8:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mF+=charge
  props=8 if(c5 or ci==0)else 0;jM=40+props
  hY=mF+32;gB=24;fy=m*wlit
  if kZ=="uncompressed":
   choice="uncompressed"
  elif kZ=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jM+hY<=gB+
    fy else"uncompressed")
  if dq or ci==0:
   reset="dict+state+props"
  elif c5:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   jD=jM;ib=hY
  else:
   jD=gB;ib=fy;reset="uncompressed"
  chunk_headers+=jD;chunk_payloads+=ib
  s8=(gB+fy-jD-ib)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jD,ib,s8))
  counts[choice+"_chunk"]+=1;spread=jD/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   le=32/m
   for t in range(m):
    allocated[base+t]+=le
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;k8+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,k8))
    element_bases.append(charge);hB=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(hB):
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
   k8+=ib
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    ib,k8))
   element_bases.append(ib)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kX=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kX)//8
  )
 varints=(eb(1),eb(unpadded),eb(n)
  )
 nT=8+sum(varints);lN=nT+(-nT)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kX,"index":lN,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(k1),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eE=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dK=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dJ=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
c7=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def de(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(eE)-1):
  if eE[idx]<=ml<eE[idx+1]:
   return(257+idx,eE[idx],dK[idx])
 return 285,258,0
def cu(of):
 of=min(max(of,1),32768)
 for idx in range(len(dJ)-1):
  if dJ[idx]<=of<dJ[idx+1]:
   return(idx,dJ[idx],c7[idx])
 return(29,dJ[29],c7[29])
def mW(lengths):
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
def nM(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kc=False,kS="dynamic",container_mode="primary",
 jO=None,cO=0):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 wlit=max(1,ne(v))if v else 0
 if jO:
  chunks=[seq[i:i+jO]for i in range(0,n,jO)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 k8=0;decoded=[];ok=True;qb=tuple(0 for _ in range(286))
 ly=tuple(0 for _ in range(30));qa=tuple(0 for _ in range(19))
 nH=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jO if jO else 0);m=len(chunk)
  fc=g0(set(chunk))
  sym_of={x:i for i,x in enumerate(fc)};raw=[]
  if kS=="stored":
   raw=[]
  elif kS=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kG(chunk,i,window,max_len,overlap,kc);emit=ell<min_match
    if lazy and not emit and i+1<m:
     p6,_dn=kG(chunk,i+1,window,max_len,overlap,kc
      )
     if p6>=ell+1:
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
    ll_freq[de(ell)[0]]+=1;dist_freq[cu(arg)[0]]+=1
  if kS!="stored":
   ll_freq[256]+=1
  if kS in("dynamic","static"):
   hW=bS(ll_freq,list(range(286)),15)
   fe=bS(dist_freq,list(range(30)),15)
  elif kS=="fixed":
   hW={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fe={x:5 for x in range(30)}
  else:
   hW={x:0 for x in range(286)};fe={x:0 for x in range(30)}
  sv=[hW[x]for x in range(286)]
  nr=[fe[x]for x in range(30)]
  if kS in("dynamic","static"):
   rle=mW(sv+nr);rW=Counter(sym for sym,_t,_e in rle)
   hv=bS(rW,list(range(19)),7)
   table=sum(hv[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kS=="fixed":
   rle=[];hv={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hv={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qb=tuple(sv);ly=tuple(nr)
   qa=tuple(hv[x]for x in range(19));nH=list(rle)
  mF=0;me=0;h0=0
  if kS=="stored":
   mF=m*wlit;k8+=mF
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mF,
    k8))
   element_bases.append(mF)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hW[sym_of[arg]];me+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=de(ell);dsym,_db,dextra=cu(arg)
     charge=(hW[lsym]+lextra+fe[dsym]+dextra);h0+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hB=chunk[start:start+ell]
     for x in set(hB):
      covering_counts[x]+=1
     for x in hB:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mF+=charge;k8+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k8))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  p8=(0 if kS=="stored"else hW[256])
  if kS!="stored":
   k8+=p8
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,p8,
    k8))
   element_bases.append(p8);counts["eob"]+=1
  if kS=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mF+p8))%8
  gzip_header=80+cO;trailer=64;gx=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gx=0
  h3=(gzip_header+block_header+gx+mF+
   p8+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gx;split["tokens"]+=mF;split["eob"]+=p8
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,me+h0,me,h0
   ,gzip_header,block_header,gx,mF,p8,padding,
   trailer,h3))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qb
  ,"dist_lengths":ly,"cl_lengths":qa,"rle":nH,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def o7(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kc=False,kS="dynamic",container_mode="primary",
 jO=None,cO=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 wlit=max(1,ne(v))if v else 0
 if jO:
  chunks=[seq[i:i+jO]for i in range(0,n,jO)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 k8=0;decoded=[];ok=True;qb=tuple(0 for _ in range(286))
 ly=tuple(0 for _ in range(30));qa=tuple(0 for _ in range(19))
 nH=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jO if jO else 0);m=len(chunk)
  fc=g0(set(chunk))
  sym_of={x:i for i,x in enumerate(fc)};raw=[]
  if kS=="stored":
   raw=[]
  elif kS=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kG(chunk,i,window,max_len,overlap,kc);emit=ell<min_match
    if lazy and not emit and i+1<m:
     p6,_dn=kG(chunk,i+1,window,max_len,overlap,kc
      )
     if p6>=ell+1:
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
    ll_freq[de(ell)[0]]+=1;dist_freq[cu(arg)[0]]+=1
  if kS!="stored":
   ll_freq[256]+=1
  if kS in("dynamic","static"):
   hW=bS(ll_freq,list(range(286)),15)
   fe=bS(dist_freq,list(range(30)),15)
  elif kS=="fixed":
   hW={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fe={x:5 for x in range(30)}
  else:
   hW={x:0 for x in range(286)};fe={x:0 for x in range(30)}
  sv=[hW[x]for x in range(286)]
  nr=[fe[x]for x in range(30)]
  if kS in("dynamic","static"):
   rle=mW(sv+nr);rW=Counter(sym for sym,_t,_e in rle)
   hv=bS(rW,list(range(19)),7)
   table=sum(hv[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kS=="fixed":
   rle=[];hv={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hv={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qb=tuple(sv);ly=tuple(nr)
   qa=tuple(hv[x]for x in range(19));nH=list(rle)
  mF=0;me=0;h0=0
  if kS=="stored":
   mF=m*wlit;k8+=mF
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mF,
    k8))
   element_bases.append(mF)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hW[sym_of[arg]];me+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=de(ell);dsym,_db,dextra=cu(arg)
     charge=(hW[lsym]+lextra+fe[dsym]+dextra);h0+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hB=chunk[start:start+ell]
     for x in set(hB):
      covering_counts[x]+=1
     for x in hB:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mF+=charge;k8+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k8))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  p8=(0 if kS=="stored"else hW[256])
  if kS!="stored":
   k8+=p8
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,p8,
    k8))
   element_bases.append(p8);counts["eob"]+=1
  if kS=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mF+p8))%8
  zlib_header=16+cO;trailer=32;gx=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gx=0
  h3=(zlib_header+block_header+gx+mF+
   p8+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gx;split["tokens"]+=mF;split["eob"]+=p8
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,me+h0,me,h0
   ,zlib_header,block_header,gx,mF,p8,padding,
   trailer,h3))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qb
  ,"dist_lengths":ly,"cl_lengths":qa,"rle":nH,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rH(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kc=False,kS="dynamic",container_mode="primary",
 jO=None,cO=0):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 wlit=max(1,ne(v))if v else 0
 if jO:
  chunks=[seq[i:i+jO]for i in range(0,n,jO)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 k8=0;decoded=[];ok=True;qb=tuple(0 for _ in range(286))
 ly=tuple(0 for _ in range(30));qa=tuple(0 for _ in range(19))
 nH=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jO if jO else 0);m=len(chunk)
  fc=g0(set(chunk))
  sym_of={x:i for i,x in enumerate(fc)};raw=[]
  if kS=="stored":
   raw=[]
  elif kS=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kG(chunk,i,window,max_len,overlap,kc);emit=ell<min_match
    if lazy and not emit and i+1<m:
     p6,_dn=kG(chunk,i+1,window,max_len,overlap,kc
      )
     if p6>=ell+1:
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
    ll_freq[de(ell)[0]]+=1;dist_freq[cu(arg)[0]]+=1
  if kS!="stored":
   ll_freq[256]+=1
  if kS in("dynamic","static"):
   hW=bS(ll_freq,list(range(286)),15)
   fe=bS(dist_freq,list(range(30)),15)
  elif kS=="fixed":
   hW={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fe={x:5 for x in range(30)}
  else:
   hW={x:0 for x in range(286)};fe={x:0 for x in range(30)}
  sv=[hW[x]for x in range(286)]
  nr=[fe[x]for x in range(30)]
  if kS in("dynamic","static"):
   rle=mW(sv+nr);rW=Counter(sym for sym,_t,_e in rle)
   hv=bS(rW,list(range(19)),7)
   table=sum(hv[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kS=="fixed":
   rle=[];hv={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hv={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qb=tuple(sv);ly=tuple(nr)
   qa=tuple(hv[x]for x in range(19));nH=list(rle)
  mF=0;me=0;h0=0
  if kS=="stored":
   mF=m*wlit;k8+=mF
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mF,
    k8))
   element_bases.append(mF)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hW[sym_of[arg]];me+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=de(ell);dsym,_db,dextra=cu(arg)
     charge=(hW[lsym]+lextra+fe[dsym]+dextra);h0+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hB=chunk[start:start+ell]
     for x in set(hB):
      covering_counts[x]+=1
     for x in hB:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mF+=charge;k8+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k8))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  p8=(0 if kS=="stored"else hW[256])
  if kS!="stored":
   k8+=p8
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,p8,
    k8))
   element_bases.append(p8);counts["eob"]+=1
  if kS=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mF+p8))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cO if mi==0 else 0;gx=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gx=0
  h3=(local_header+central_directory+eocd+extra+block_header+
   gx+mF+p8+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gx;split["tokens"]+=mF;split["eob"]+=p8
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,me+h0,me,h0
   ,local_header,block_header,gx,mF,p8,padding,
   central_directory,eocd,extra,h3))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qb
  ,"dist_lengths":ly,"cl_lengths":qa,"rle":nH,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if kS=="stored"else 8)}
iD=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def iP(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(iD,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fT(header):
 return sum(header)
def rv(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",lk=None):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if lk:
  chunks=[seq[i:i+lk]for i in range(0,n,lk)]or[[]]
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
 f5=0;jo=0
 if fmt in("pax","longname"):
  f5=1;jo=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 eg=0;fY=0;fb=0;jD=0;eh=0
 k8=0;decoded=[];ok=True;hK=None;lz=0;q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rr=m*wlit;data_bytes=dict_bytes+(rr+7)//8;data_bits=rr
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  hs=((data_bytes+511)//512)*512 if data_bytes else 0
  nc=hs-data_bytes
  hdr=iP(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hK=hdr;lz=data_bytes
  jD+=4096;eh+=8*hs;eg+=data_bits
  fY+=byte_pad;fb+=nc;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=hs//512
  ot.append((ei,m,fmt,data_mode,m,4096,8*hs,8*nc+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   k8+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 p7=8*512*end_blocks
 subtotal_bytes=512*f5+(512 if f5 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in ot)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jU=8*record_bytes;lr=8*jo;nD=len(chunks)
 split={"header_name":800*nD,"header_rest":3296*nD,
  "extra_entry":lr,"data_bits":eg,"dictionary":8*
  dict_bytes*nD if data_mode=="dictionary"else 0,"byte_padding":
  fY,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in ot)),"end_blocks":p7,"record_padding":
  jU}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=eg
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
 checksum=fT(hK)if hK else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":nD,
  "chunk_size":lk or 0,"window":blocking,"per_chunk":tuple(
  ot),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":eh,"packed_bytes":
  eh//8,"metadata":{"bytes":total_bytes,"pack":nD,
  "unpack":end_blocks,"files":nD+f5,"name_bytes":len(
  name)},"lit_bits":eg,"rep_bits":fY,"exp_bits":
  split["block_padding"],"uncomp_bits":jU,"files":nD+
  f5,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":lz,
  "data_blocks_bytes":((lz+511)//512)*512 if lz else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gI=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gM(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mU(fmt,lJ,qN):
 total=lJ+qN+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eW(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nn(seq,fmt="newc",trailer=True,archive_block=512,ol=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 lk=None):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if lk:
  chunks=[seq[i:i+lk]for i in range(0,n,lk)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  name=b"x"
 elif ol=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 eg=0;fY=0;k8=0;decoded=[];ok=True;q1=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 lA=();lz=0;jt=0;fg=0;subtotal_bytes=0
 def jo(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def m3(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jo(kind)
  hdr,_vals=gM(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mU(fmt,len(hdr),len(ename));dpad=eW(fmt,len(edata))
  tg=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tg
  subtotal_bytes+=tg;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  m3(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  hdr,vals=gM(name,data_bytes,fmt=fmt,check=check)
  npad=mU(fmt,len(hdr),len(name));dpad=eW(fmt,data_bytes)
  if ei==0:
   lA=vals;lz=data_bytes;jt=check;fg=dpad
  sA=6 if fmt!="binary"else 2;split["header_magic"]+=8*sA
  split["header_fields"]+=8*(len(hdr)-sA);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jk=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jk
  eg+=data_bits;fY+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ot.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 if extra_entry=="hardlink":
  m3("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gM(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mU(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  iS=(-subtotal_bytes)%archive_block
 else:
  iS=0
 split["archive_padding"]=8*iS;total=sum(split.values())
 ib=eg
 if container_mode=="data_only":
  total=ib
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
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nD=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nD,"chunk_size":lk or 0,"window":archive_block,
  "per_chunk":tuple(ot),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(lz+fg),
  "packed_bytes":lz+fg,"metadata":{"bytes":
  total_bytes,"pack":nD,"unpack":1 if trailer else 0,"files":
  nD+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":eg,"rep_bits":fY,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  nD+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jt,"check_hex":"%08x"%jt,
  "data_bytes":lz,"data_padded_bytes":lz+fg,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":iS,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":lA,
  "header_hex":tuple("%08x"%x for x in lA),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":ot[0][5]//8 if ot else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
kh=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mS=b"!<arch>\n";eA=b"!<thin>\n"
def kt(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gK(data_bytes):
 return data_bytes%2
def rQ(seq,fmt="primary",ol="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",lk=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if lk:
  chunks=[seq[i:i+lk]for i in range(0,n,lk)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="x/"
 elif ol=="no_slash":
  member_name="identifiers"
 elif ol=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 eg=0;fY=0;k8=0;decoded=[];ok=True;q1=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 lA=();f9=();lz=0;fg=0;lu=()
 f6=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def m4(kb):
  nonlocal lu,f6
  hdr,vals,renders=kt("//",len(kb),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gK(len(kb));tg=60+len(kb)+dpad
  split["extra_member"]+=8*tg;counts["extra_member"]+=1;lu=vals
  f6=renders
 if fmt=="gnu"or ol=="long":
  m4((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=kt("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;lu=vals
  f6=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
   name_field="#1/11";mA=data_bytes+11;split["extra_member"]+=88
   dpad=gK(mA)
  elif fmt=="gnu"or ol=="long":
   name_field="/0";mA=data_bytes;dpad=gK(data_bytes)
  else:
   name_field=member_name;mA=data_bytes;dpad=gK(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=kt(name_field,mA,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   lA=vals;f9=renders;lz=data_bytes;fg=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;eg+=data_bits
  fY+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  ot.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 total=sum(split.values());ib=0 if fmt=="thin"else eg
 if container_mode=="data_only":
  total=ib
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
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nD=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nD,"chunk_size":lk or 0,"window":68,"per_chunk":tuple(
  ot),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else lz)+
  fg),"packed_bytes":(0 if fmt=="thin"else lz)+
  fg,"metadata":{"bytes":total_bytes,"pack":nD,
  "unpack":extra_n,"files":nD+extra_n,"name_bytes":len(member_name
  )},"lit_bits":eg,"rep_bits":fY,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":nD+
  extra_n,"extra_n":extra_n,"archive_blocks":nD+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":lz,"check_hex":str(
  lz).ljust(10),"data_bytes":lz,"data_padded_bytes":
  lz+fg,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fg,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":lA,
  "header_hex":f9,"trailer_vals":lu,"trailer_hex":
  f6,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eI=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dL=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def m0(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gZ(value):
 return len(m0(value))
def kK(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kJ(fields):
 size=len(fields);body=m0(size)+fields;crc=kK(body)
 return crc.to_bytes(4,"little")+body,crc,size
def d5(solid=False):
 fields=(m0(1)+m0(0)+m0(1 if solid else 0))
 return kJ(fields)
def e2():
 fields=(m0(5)+m0(0)+m0(0))
 return kJ(fields)
def d4(name,data_bytes,rA=None):
 if rA is None:
  rA=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rA,32,0,2,len(name_b))
 fields=b"".join(m0(x)for x in vals)+name_b;block,crc,size=kJ(fields)
 renders=tuple(tuple(m0(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gZ(size)),("type",1),(
  "header_flags",1),("data_size",gZ(data_bytes)),("file_flags",
  1),("unpacked_size",gZ(rA)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gZ(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def q5(seq,rar4=False,solid=False,extra_block=None,ol=
 "primary",container_mode="primary",data_mode="wlit",lk=None,
 gw=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if lk or gw:
  size=lk or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="x"
 elif ol=="long":
  member_name="a"*101
 elif ol=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 eg=0;fY=0;k8=0;decoded=[];ok=True;q1=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 jq={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*jq[extra_block];counts["extra_member"]+=1
 first={};tp=len(chunks)if gw else 1;oJ=7 if rar4 else 8
 l8=13 if rar4 else 8;split["signature"]+=8*oJ*tp
 split["main_header"]+=8*l8*tp;split["end_header"]+=64*tp
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  directory=ol=="directory";stored=0 if directory else data_bytes
  rA=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=d4(member_name,stored,
   rA)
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
  eg+=data_bits;fY+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ot.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 total=sum(split.values())
 ib=0 if ol=="directory"else eg
 if container_mode=="data_only":
  total=ib
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  nu=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in nu)
  for k in nu:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nD=len(chunks);total_bytes=total//8
 main_block,main_crc,ma=d5(solid)
 nB,sd,nC=e2()
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nD,"chunk_size":(lk or 4096)if(lk or
  gw)else 0,"window":51,"per_chunk":tuple(ot),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":nD,"unpack":extra_n,
  "files":nD+extra_n,"name_bytes":len(member_name)},"lit_bits":
  eg,"rep_bits":fY,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":nD+extra_n,"extra_n"
  :extra_n,"archive_blocks":nD+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  m0(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+nD+extra_n+(2*(tp-1)if gw else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,ma,sd,nC),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,nC,sd),
  "trailer_hex":tuple(tuple(m0(x))for x in(5,0,0)),"magic":
  dL if rar4 else eI,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eB=tuple(b"MSCF")
def pu(value):
 return int(value).to_bytes(2,"little")
def pv(value):
 return int(value).to_bytes(4,"little")
def pN(seq,gA=0,reserved_area=False,ov=False,
 set_id=0,nS=0,ol="primary",container_mode="primary",
 data_mode="wlit",lk=None,jw=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk or jw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="x"
 elif ol=="long":
  member_name="a"*101
 elif ol=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=ol=="directory";files=len(chunks)
 folders=files if jw else 1
 jo=12 if reserved_area else 24 if ov else 0
 extra_n=1 if reserved_area else 2 if ov else 0
 flags=0x0004 if reserved_area else 0x0003 if ov else 0
 coff_files=36+jo+8*folders;hu=16+len(member_name)+1
 data_start=coff_files+hu*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();ot=[];k0=[];eg=0
 fY=0;k8=0;decoded=[];ok=True;q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  eg+=data_bits;fY+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ot.append((ei,m,"cab",data_mode,m,8*hu,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 total_blocks=sum(r["blocks"]for r in k0)
 ip=sum(r["stored"]for r in k0)
 total_bytes=data_start+ip+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jw:
  for row in k0:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 b1=[r["blocks"]for r in k0]if jw else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if ov else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else eg,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fY}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ib=0 if directory else eg
 if container_mode=="data_only":
  total=ib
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
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0]
 ju=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nS,folder_starts[0],total_blocks,gA,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pv(total_bytes)),tuple(pv(
  coff_files)),tuple(pv(folder_starts[0])),tuple(pu(
  total_blocks)),tuple(pu(gA)),tuple(pv(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(ot)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pv(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  ip,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,ju,ju,first["blocks"]),
  "trailer_hex":(tuple(pv(0)),tuple(pu(ju)),tuple(
  pu(ju))),"magic":eB,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hu,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gA
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  b1),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rK=(0x60,0xEA)
def pr(value):
 return int(value).to_bytes(2,"little")
def pt(value):
 return int(value).to_bytes(4,"little")
def pq(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pH(seq,method=0,nI=None,extended=False,ec=0
 ,file_comment=0,ol="primary",container_mode="primary",data_mode=
 "wlit",lk=None):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="x"
 elif ol=="long":
  member_name="a"*101
 elif ol=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hd="identifiers.arj";directory=ol=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);l9={"volume":0x04,"chapter":0x08}.get(nI,0)
 file_flags=0x01 if nI=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if ec else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hd)+1+ec+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();ot=[];k0=[];eg=0
 fY=0;k8=0;decoded=[];ok=True;q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eg+=data_bits;fY+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ot.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 ip=sum(r["stored"]for r in k0)
 total_bytes=main_block+files*file_block+ip+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hd),"main_name_nul":8
  ,"main_comment":8*ec,"main_comment_nul":8,"main_crc":32,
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
  directory else eg,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fY,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ib=0 if directory else eg
 if container_mode=="data_only":
  total=ib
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
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0];archive_blocks=files+2
 l7=(pr(0xEA60)+pr(30)+bytes([30,11,1,2,l9,0,
  2,0])+pt(0)+pt(0)+pt(total_bytes)+pt(0)+
  pr(0)+pr(0)+bytes([0,0]))
 assert len(l7)==34
 main_crc=pq(l7+hd.encode()+b"\x00"+b"c"*
  ec+b"\x00")
 lw=(pr(0xEA60)+pr(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+pt(0)+pt(first["stored"])+
  pt(first["stored"])+pt(pq(first["payload"]))+pr
  (0)+pr(0x20)+pr(0))
 assert len(lw)==34
 file_crc=pq(lw+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,l9,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pq(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(l7),tuple(hd.encode()),(0,),tuple(
  pt(main_crc)),tuple(lw),tuple(member_name.encode()),(0,),
  tuple(pt(file_crc)),tuple(pr(0xEA60)+pr(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(ot),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pt(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  ip,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,l9,file_flags),"trailer_hex":(
  tuple(pr(0xEA60)),tuple(pr(0)),tuple(pt(main_crc))),
  "magic":rK,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,l9,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
iC="-lh0-"
def pz(value):
 return int(value).to_bytes(2,"little")
def pA(value):
 return int(value).to_bytes(4,"little")
def kF(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def fL(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qu(seq,method="-lh0-",level=1,f4=None,ol=
 "primary",container_mode="primary",data_mode="wlit",lk=None):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="x"
 elif ol=="long":
  member_name="a"*101
 elif ol=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=ol=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fL(f4)
 extra_n=1 if f4 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cQ=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 k0=[];eg=0;fY=0;k8=0;decoded=[];ok=True
 q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eg+=data_bits;fY+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ot.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 ip=sum(r["stored"]for r in k0)
 total_bytes=files*header_block+ip+1;sl=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sl*files,"os_id":8*sl*files,"extended_size":16*sl*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else eg,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fY,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ib=0 if directory else eg
 if container_mode=="data_only":
  total=ib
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
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0];archive_blocks=files+1
 crc16=kF(first["payload"])
 body=(method.encode()+pA(first["stored"])+pA(first["stored"]
  )+pA(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pz(crc16)+b"U"+pz(len(extended_data)))
 assert len(body)==cQ;checksum=sum(body)%256
 mA=(pz(cQ)if level==2 else bytes([
  cQ]))
 header_bytes=(mA+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cQ,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mA),(checksum,),tuple(method.encode()),tuple(
  pA(first["stored"])),tuple(member_name.encode()),tuple(pz(
  crc16)),(0x55,)if level else(),tuple(pz(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(ot),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ip,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pz(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
iy=2;ix=0x1A
def po(value):
 return int(value).to_bytes(2,"little")
def pp(value):
 return int(value).to_bytes(4,"little")
def ku(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pG(seq,method=2,ol="primary",container_mode="primary",
 data_mode="wlit",lk=None):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="x"
 elif ol=="long13":
  member_name="a"*13
 elif ol=="truncated":
  member_name=("a"*101)[:13]
 elif ol=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 lv=member_name[:13];sL=13-len(lv)
 directory=ol=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();ot=[];k0=[];eg=0
 fY=0;k8=0;decoded=[];ok=True;q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eg+=data_bits;fY+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ot.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 ip=sum(r["stored"]for r in k0)
 total_bytes=files*header_block+ip+2
 split={"marker":8*files,"method":8*files,"filename":8*len(lv)*
  files,"nul_padding":8*sL*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else eg,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fY,
  "end_marker":16}
 total=sum(split.values());ib=0 if directory else eg
 if container_mode=="data_only":
  total=ib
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
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0];archive_blocks=files+1
 crc16=ku(first["payload"]);field=lv.encode()+bytes(sL)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pp(first["stored"])+
  po(0x0021)+po(0)+po(crc16)+pp(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,lv,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(lv),sL,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pp(first["stored"
  ])),tuple(po(0x0021)),tuple(po(crc16)),tuple(pp(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(ot),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ip,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sL,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(po(crc16))),"magic":(
  0x1A,method),"namesize":len(lv),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(lv),sL),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
iE=0;pl=0xFDC4A7DC
def pD(value):
 return int(value).to_bytes(2,"little")
def pE(value):
 return int(value).to_bytes(4,"little")
def kN(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def kO(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rI(seq,method=0,ol="primary",container_mode="primary",
 data_mode="wlit",lk=None,ec=0,f2=0,
 to=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="x"
 elif ol=="long13":
  member_name="a"*13
 elif ol=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 lv=member_name[:13];sL=13-len(lv);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if ec else 0)+(1 if f2 else 0)+(1 if
  to else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();ot=[];k0=[];eg=0
 fY=0;k8=0;decoded=[];ok=True;q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eg+=data_bits;fY+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ot.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 ip=sum(r["stored"]for r in k0)
 jo=ec+files*(f2+to)
 total_bytes=archive_block_bytes+ec+files*header_block+jo\
  -ec+ip
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(lv)*files,
  "nul_padding":8*sL*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jo,"data_bits":0 if directory else eg,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fY}
 total=sum(split.values());ib=0 if directory else eg
 hc=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 lj=tuple(k for k in split if k not in hc and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=ib
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hc)
  for k in hc:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in lj)
  for k in lj:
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
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0];archive_blocks=files+1
 crc16=kN(first["payload"]);field=lv.encode()+bytes(sL)
 assert len(field)==13;first_offset=archive_block_bytes+ec;offsets=[]
 pos=first_offset
 for r in k0:
  offsets.append(pos);pos+=header_block+to+f2+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kN(first["payload"])
 crc32=kO(first["payload"])
 bY=archive_block_bytes if ec else 0
 cL=(offsets[0]+header_block+to if f2 else
  0)
 next_offset=offsets[1]if files>1 else 0
 fX=(pE(pl)+pE(first_offset)+pE(0)+
  bytes([2,10])+pE(bY)+pD(ec)+
  bytes(12)+bytes(2))
 assert len(fX)==34
 jk=(pE(pl)+pE(next_offset)+pE(offsets[0
  ])+pD(0x0021)+pD(0)+pD(crc16)+pE(first["stored"
  ])+pE(first["stored"])+bytes([2,10,deleted,0])+pE(
  cL)+pD(f2)+field+bytes([to,0])+
  pE(crc32)+bytes(1))
 assert len(jk)==header_block;header_bytes=fX+jk
 checksum=crc16
 header_vals=(pl,first_offset,0,2,10,bY,
  ec,12,pl,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cL,
  f2,lv,to,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(lv),sL,13,method)
 header_hex=(tuple(pE(pl)),tuple(pE(first_offset)),
  tuple(pE(0)),(2,),(10,),tuple(pE(bY)),
  tuple(pD(ec)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pE(pl)),tuple(pE(next_offset)),tuple(pE(
  offsets[0])),tuple(pD(0x0021)),tuple(pD(0)),tuple(pD(
  crc16)),tuple(pE(first["stored"])),tuple(pE(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pE(cL)),tuple(
  pD(f2)),tuple(field),(to,),(0,),tuple(pE(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(ot),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ip,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sL,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pD(crc16))),"magic":(
  pl,),"namesize":len(lv),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(lv),sL),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
kn=b"PACK"
def pB(value):
 return int(value).to_bytes(4,"little")
def qZ(seq,ol="primary",container_mode="primary",data_mode=
 "wlit",lk=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="x"
 elif ol=="long56":
  member_name="a"*56
 elif ol=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 lv=member_name[:56];sL=56-len(lv);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 k0=[];eg=0;fY=0;k8=0;decoded=[];ok=True
 q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eg+=data_bits;fY+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ot.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 ip=sum(r["stored"]for r in k0);jo=0
 total_bytes=archive_block_bytes+ip+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(lv)*files,"nul_padding":8*sL*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  eg,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fY}
 total=sum(split.values());ib=eg
 hc=("magic","directory_offset","directory_length")
 lj=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=ib
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hc)
  for k in hc:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lj)
  for k in lj:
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
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0];archive_blocks=files+1
 field=lv.encode()+bytes(sL);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in k0:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in k0:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fX=(kn+pB(dir_offset)+pB(dir_length))
 assert len(fX)==12
 jk=(field+pB(offsets[0])+pB(first["stored"]))
 assert len(jk)==header_block;header_bytes=fX+jk
 header_vals=("PACK",dir_offset,dir_length,lv,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lv),sL,56,0,layout,data_mode)
 header_hex=(tuple(kn),tuple(pB(dir_offset)),tuple(pB
  (dir_length)),tuple(field),tuple(pB(offsets[0])),tuple(pB(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(ot),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ip,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sL,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  lv),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(lv),sL),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
kp=b"PWAD"
def pC(value):
 return int(value).to_bytes(4,"little")
def rC(seq,ol="primary",l6="primary",container_mode=
 "primary",data_mode="wlit",lk=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="X"
 elif ol=="lower":
  member_name="identifi"
 elif ol=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 lv=member_name[:8];sL=8-len(lv)
 magic=b"IWAD"if l6=="iwad"else kp;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 k0=[];eg=0;fY=0;k8=0;decoded=[];ok=True
 q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eg+=data_bits;fY+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ot.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 ip=sum(r["stored"]for r in k0);jo=0
 total_bytes=archive_block_bytes+ip+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(lv)*files,"nul_padding":8*
  sL*files,"extra_entry":0,"data_bits":eg,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fY}
 total=sum(split.values());ib=eg
 hc=("magic","numlumps","infotableofs")
 lj=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=ib
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hc)
  for k in hc:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lj)
  for k in lj:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0];archive_blocks=files+1
 field=lv.encode()+bytes(sL);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in k0:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in k0:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fX=(magic+pC(files)+pC(dir_offset))
 assert len(fX)==12
 jk=(pC(offsets[0])+pC(first["stored"])+field)
 assert len(jk)==header_block;header_bytes=fX+jk
 header_vals=(magic.decode(),files,dir_offset,lv,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lv),sL,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pC(files)),tuple(pC(
  dir_offset)),tuple(pC(offsets[0])),tuple(pC(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(ot),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ip,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sL,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(lv),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lv),sL),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eD=b"KenSilverman"
def pw(value):
 return int(value).to_bytes(4,"little")
def qf(seq,ol="primary",ro="primary",container_mode=
 "primary",data_mode="wlit",lk=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="X.DAT"
 elif ol=="lower":
  member_name="identifi.dat"
 elif ol=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 lv=member_name[:12];sL=12-len(lv)
 signature=b"kensilverman"if ro=="lower_sig"else eD;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 k0=[];eg=0;fY=0;k8=0;decoded=[];ok=True
 q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eg+=data_bits;fY+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ot.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 ip=sum(r["stored"]for r in k0);jo=0
 total_bytes=archive_block_bytes+ip+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(lv)*files
  ,"nul_padding":8*sL*files,"size":32*files,"extra_entry":0,
  "data_bits":eg,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fY}
 total=sum(split.values());ib=eg
 hc=("signature","numfiles");lj=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=ib
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hc)
  for k in hc:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lj)
  for k in lj:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0];archive_blocks=files+1
 field=lv.encode()+bytes(sL);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in k0:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in k0:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fX=(signature+pw(files));assert len(fX)==16
 jk=(field+pw(first["stored"]));assert len(jk)==header_block
 header_bytes=fX+jk
 header_vals=(signature.decode(),files,dir_offset,lv,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lv),sL,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pw(files)),tuple(pw(
  dir_offset)),tuple(field),tuple(pw(first["stored"])),tuple(
  pw(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(ot),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ip,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sL,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lv),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lv),sL),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eF=b"DHF"
def px(value):
 return int(value).to_bytes(4,"little")
def qi(seq,ol="primary",ro="primary",container_mode=
 "primary",data_mode="wlit",lk=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 size=lk
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ol=="short":
  member_name="X.DAT"
 elif ol=="lower":
  member_name="identifiers.d"
 elif ol=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 lv=member_name[:13];sL=13-len(lv)
 signature=b"dhf"if ro=="lower_sig"else eF;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ot=[]
 k0=[];eg=0;fY=0;k8=0;decoded=[];ok=True
 q1=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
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
  k0.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eg+=data_bits;fY+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ot.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
   elements.append((len(elements)+1,ei,"literal",q1+t+1,1,(x,index[
    x]),charge,k8))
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
  q1+=m
 ip=sum(r["stored"]for r in k0);jo=0
 total_bytes=archive_block_bytes+ip+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(lv)*files
  ,"nul_padding":8*sL*files,"size":32*files,"extra_entry":0,
  "data_bits":eg,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fY}
 total=sum(split.values());ib=eg
 hc=("signature","numfiles");lj=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=ib
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hc)
  for k in hc:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lj)
  for k in lj:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ib
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k0[0];archive_blocks=files+1
 field=lv.encode()+bytes(sL);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in k0:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in k0:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fX=(signature+px(files));assert len(fX)==7
 jk=(field+px(first["stored"]));assert len(jk)==header_block
 header_bytes=fX+jk
 header_vals=(signature.decode(),files,dir_offset,lv,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lv),sL,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(px(files)),tuple(px(
  dir_offset)),tuple(field),tuple(px(first["stored"])),tuple(
  px(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ib,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(ot),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ip,"packed_bytes":ip,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eg,"rep_bits":
  fY,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ip,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sL,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lv),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lv),sL),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
iB=b"(This file must be converted with BinHex 4.0)"
fC=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fC)==64;assert len(iB)==45
def kB(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dT(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gR(data):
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
def kC(data,rj):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rj and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qj(seq,iU="primary",line_mode="lf",wrap=64,ol=
 "primary",oU="primary",gr="empty",ri="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if ol=="short":
  member_name="X.DAT"
 elif ol=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oT="BINA"if oU=="bina_muse"else"TEXT"
 r0="MUSE"if oU=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 ra=payload if gr=="copy"else b"";name_bytes=member_name.encode()
 lK=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oT.
  encode()+r0.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(ra).to_bytes(4,"big"))
 lG=kB(lK);pY=kB(payload)
 ih=kB(ra);header=lK+lG.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pY.to_bytes(2,"big")+ra+ih.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=lK+payload+ra
 else:
  binary=(header+payload+pY.to_bytes(2,"big")+ra+ih
   .to_bytes(2,"big"))
 ho=len(binary)
 if ri=="run":
  rle,escaped=gR(binary)
 else:
  rle,escaped=dT(binary)
 oE=len(rle);encoded_chars=(8*oE+5)//6
 qY=encoded_chars*6-8*oE
 acc=int.from_bytes(rle,"big")<<qY if oE else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fC[(acc>>shift)&63])
 sc="".join(chars).encode();assert len(sc)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[sc[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lS=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=iB
 if iU in("no_banner","banner_excluded"):
  iV=b"";iT=0;e9=0
 elif iU=="banner_no_lf":
  iV=banner;iT=8*len(banner);e9=0
 else:
  iV=banner+eol;iT=8*len(banner);e9=8*len(eol)
 if iU=="colons_lfs_excluded":
  text=banner+sc
  split={"banner":iT,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(iV+b":"+body+b":"+eol)
  split={"banner":iT,"banner_lf":e9,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lS,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if iU not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if iU=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif iU=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if iU!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=sc:
   ok=False
  rev={c:i for i,c in enumerate(fC)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qY and value&((1<<qY)-1):
   ok=False
  rh=(value>>qY).to_bytes(oE,"big")if oE else b""
  if rh!=rle:
   ok=False
  i5=kC(rh,ri=="run")
  if i5!=binary:
   ok=False
  if container_mode=="no_header":
   fork=i5[:data_bytes]if i5 else b""
   rest=i5[data_bytes:]if i5 else b""
   if len(rest)!=4+len(ra):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pY:
    ok=False
   elif rest[2:2+len(ra)]!=ra:
    ok=False
   elif int.from_bytes(rest[2+len(ra):],"big")!=ih:
    ok=False
  elif container_mode=="no_crcs":
   fork=i5[len(lK):len(lK)+data_bytes]if i5 else b""
   if i5[:len(lK)]!=lK:
    ok=False
  else:
   if i5[:len(header)]!=header:
    ok=False
   fork=i5[len(header):len(header)+data_bytes]if i5 else b""
   tail=i5[len(header)+data_bytes:]if i5 else b""
   if len(tail)!=4+len(ra):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pY:
    ok=False
   elif tail[2:2+len(ra)]!=ra:
    ok=False
   elif int.from_bytes(tail[2+len(ra):],"big")!=ih:
    ok=False
   if kB(lK)!=lG:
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
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(iB.decode(),member_name,0,oT,r0,0,
  data_bytes,len(ra),lG,pY,ih,ho,
  oE,escaped,encoded_chars,lS,qY,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oT.encode()),tuple(r0.
  encode()),tuple(lG.to_bytes(2,"big")),tuple(pY.to_bytes(2
  ,"big")),tuple(ih.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(ra)),("encoded_chars",encoded_chars),("lines"
  ,lS))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":ot,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*oE,"packed_bytes":oE,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":jD,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":ho,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":ho,"archive_pad_bytes":qY,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(lG,pY,
  ih,escaped),"trailer_hex":(tuple(lG.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(iB.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lS,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":sc}
def cG(data,o5):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if o5=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cF(chars,o5):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if o5=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rB(seq,ou="644",ol="primary",line_mode="lf",
 o5="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if ol=="short":
  member_name="X.DAT"
 elif ol=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=ou;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jF=f"begin {perm} {member_name}";jE=jF.encode()+eol
 o4=b"`"if o5=="backtick"else b" ";zero_line=o4+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mg=len(chunks);f1=[];nK=0;space_count=0;la=[]
 for chunk in chunks:
  enc,pad,spaces=cG(chunk,o5);nK+=pad
  space_count+=spaces;f1.append(enc)
  if container_mode=="length_excluded":
   la.append(enc)
  else:
   la.append(bytes([32+len(chunk)])+enc)
 sc=b"".join(f1);encoded_chars=len(sc)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qO=container_mode in("no_header_end","header_end_excluded")
 lC=b""if qO else jE;lD=b""if qO else end_line
 body=b"".join(line+eol for line in la)
 text=lC+body+zero_line+lD
 split={"header":0 if qO else 8*len(jF),"header_lf":0 if
  qO else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mg,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mg,"zero_line":8*len(zero_line),
  "end_line":0 if qO else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  ia=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=o4:
    length=raw[0]-32;sb=4*((length+2)//3)
    kY=cF(raw[1:1+sb],o5)
    if kY is None or length<1:
     ok=False
     break
    parts.append(kY[:length]);raw=raw[1+sb:]
   if raw!=o4:
    ok=False
   ia=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=o4:
    ok=False;ef=lines
   else:
    ef=lines[:-1]
   if len(ef)!=mg:
    ok=False
   parts=[]
   for line in ef:
    if container_mode=="length_excluded":
     kY=cF(line,o5)
     if kY is None:
      ok=False;kY=b""
     parts.append(kY)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kY=cF(line[1:],o5)
     if kY is None:
      ok=False;kY=b""
     parts.append(kY[:length])
   ia=b"".join(parts)
   if container_mode=="length_excluded":
    ia=ia[:data_bytes]
  if ia!=payload:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"uue",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,int(perm),o5,chunk_size,
  data_bytes,mg,len(jE),encoded_chars,nK,byte_pad
  ,len(text),mg,mg,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jF.encode()),tuple(o4),tuple(b"end"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("chunks",
  mg),("encoded_chars",encoded_chars),("length_chars",mg)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":ot,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nK,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nK,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nK,"archive_pad_bytes":nK,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mg,encoded_chars,nK,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"crc32":0,
  "archive_block_bytes":len(jE)+len(zero_line)+len(end_line),
  "dir_offset":len(jE),"dir_length":mg,"offsets":(len(
  jE),),"header_bytes":jE,"uue_text":text,"uue_data":
  payload,"uue_encoded":sc}
gF=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cI(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];kg=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    kg+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gF[group])
 return bytes(out),pad,kg
def cH(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gF:
    group=gF.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rE(seq,ou="644",ol="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if ol=="short":
  member_name="X.DAT"
 elif ol=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=ou;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jF=f"begin {perm} {member_name}";jE=jF.encode()+eol
 o4=b" "if alphabet_mode=="uue"else b"+";zero_line=o4+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mg=len(chunks);f1=[];nK=0;zero_count=0;la=[]
 for chunk in chunks:
  enc,pad,zeros=cI(chunk,alphabet_mode);nK+=pad
  zero_count+=zeros;f1.append(enc)
  if container_mode=="length_excluded":
   la.append(enc)
  else:
   if alphabet_mode=="uue":
    jJ=bytes([32+len(chunk)])
   else:
    jJ=gF[len(chunk):len(chunk)+1]
   la.append(jJ+enc)
 sc=b"".join(f1);encoded_chars=len(sc)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qO=container_mode in("no_header_end","header_end_excluded")
 lC=b""if qO else jE;lD=b""if qO else end_line
 body=b"".join(line+eol for line in la)
 text=lC+body+zero_line+lD
 split={"header":0 if qO else 8*len(jF),"header_lf":0 if
  qO else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mg,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mg,"zero_line":8*len(zero_line),
  "end_line":0 if qO else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  ia=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=o4:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gF:
     length=gF.index(raw[0])
    else:
     length= -1
    sb=4*((length+2)//3)
    kY=cH(raw[1:1+sb],alphabet_mode)
    if kY is None or length<1:
     ok=False
     break
    parts.append(kY[:length]);raw=raw[1+sb:]
   if raw!=o4:
    ok=False
   ia=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=o4:
    ok=False;ef=lines
   else:
    ef=lines[:-1]
   if len(ef)!=mg:
    ok=False
   parts=[]
   for line in ef:
    if container_mode=="length_excluded":
     kY=cH(line,alphabet_mode)
     if kY is None:
      ok=False;kY=b""
     parts.append(kY)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gF:
      length=gF.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kY=cH(line[1:],alphabet_mode)
     if kY is None:
      ok=False;kY=b""
     parts.append(kY[:length])
   ia=b"".join(parts)
   if container_mode=="length_excluded":
    ia=ia[:data_bytes]
  if ia!=payload:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"xxe",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mg,len(jE),encoded_chars,nK,byte_pad
  ,len(text),mg,mg,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jF.encode()),tuple(o4),tuple(b"end"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("chunks",
  mg),("encoded_chars",encoded_chars),("length_chars",mg)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":ot,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nK,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nK,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nK,"archive_pad_bytes":nK,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mg,encoded_chars,nK,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"crc32":0,
  "archive_block_bytes":len(jE)+len(zero_line)+len(end_line),
  "dir_offset":len(jE),"dir_length":mg,"offsets":(len(
  jE),),"header_bytes":jE,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":sc,"xxe_alphabet":gF}
def ha(payload,line_size,jm,container_mode):
 pU={0,10,13,61}
 if jm=="tab":
  pU=pU|{9}
 emitted=bytearray();oW=0;sg=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pI=len(emitted)%line_size==0
  lT=(pI and c in(32,46)and jm!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);oW+=1
  elif c in pU or lT:
   emitted.append(61);emitted.append((c+64)%256);sg+=1
   if lT and c not in pU:
    line_start_escapes+=1
  else:
   emitted.append(c);oW+=1
 return(bytes(emitted),oW,sg,line_start_escapes)
def bK(emitted,container_mode):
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
def o2(seq,line_size=128,ol="primary",line_mode="crlf",
 jm="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=g0(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,ne(v))if v else 0
 if ol=="short":
  member_name="X.DAT"
 elif ol=="lower":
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
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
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
  jF=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jF=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jy=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jy+=f" pcrc32={crc32:08x}"
 jE=jF.encode()+eol;jx=jy.encode()+eol
 emitted,oW,sg,line_start_escapes=ha(payload,
  line_size,jm,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"unescaped_bytes":8*oW,
  "escape_introducers":8*(sg-line_start_escapes),"escaped_bytes":8*(
  sg-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*on,"footer":0 if qO else 8
  *len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   if f"size={data_bytes}"not in jF:
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   if f"crc32={crc32:08x}"not in jy:
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oB=len(emitted)
   while oB>0:
    take=min(line_size,oB);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oB-=take
   if pos!=len(raw):
    ok=False
   hI=b"".join(parts)
  elif not eol:
   hI=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hI=b"".join(rows)
  if hI!=emitted:
   ok=False
  ia=bK(hI,container_mode)
  if ia is None:
   ok=False;ia=b""
  if ia!=payload:
   ok=False
  if binascii.crc32(ia)&0xFFFFFFFF!=crc32:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"yenc",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,jm,line_size,
  data_bytes,on,len(jE),len(emitted),sg,byte_pad,len
  (text),oW,on,len(emitted),len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("emitted_bytes",len(emitted)),("escape_count",sg),(
  "text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*sg,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+sg,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+sg,"archive_pad_bytes":sg,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(emitted),sg,
  line_start_escapes),"trailer_hex":(tuple(jx),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jE),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jE),
  "main_block":len(jE),"file_block":len(jE),"crc32":
  crc32,"archive_block_bytes":len(jE)+len(jx),
  "dir_offset":len(jE),"dir_length":on,"offsets":(len(
  jE),),"header_bytes":jE,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pg=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pj=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def eP(payload,alphabet_mode,h9,container_mode):
 alphabet=pj if alphabet_mode=="urlsafe"else pg;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 k9=len(chars);mn=(-k9)%4
 if h9=="none"or container_mode=="padding_excluded":
  op=0
 else:
  op=mn
 sc=("".join(chars)+"="*op).encode()
 return sc,k9,op
def bo(sc,alphabet_mode):
 alphabet=pj if alphabet_mode=="urlsafe"else pg
 try:
  text=sc.decode("ascii")
 except Exception:
  return None
 rq=text.rstrip("=");op=len(text)-len(rq)
 if op>2 or"="in rq:
  return None
 if op and len(text)%4:
  return None
 if len(rq)%4==1:
  return None
 if any(c not in alphabet for c in rq):
  return None
 padded=rq+"="*((-len(rq))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def i1(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,op=eP(payload,alphabet_mode,
  h9,container_mode)
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"encoded_data_chars":8*k9,
  "padding_chars":8*op,"encoded_line_crlfs":8*len(eol)*on,
  "footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bo(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"base64",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,len(sc),len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("padding_count",op),(
  "text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"base64_text":text,"base64_data":payload,"base64_encoded":
  sc}
pe=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pb=("0123456789ABCDEFGHIJKLMNOPQRSTUV");mT={0:0,1:2,2:4,3:5,4:7,5:8}
pd={0:0,2:6,4:4,5:3,7:1}
def eL(payload,alphabet_mode,h9,container_mode):
 alphabet=pb if alphabet_mode=="hex"else pe;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mT[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 k9=len(chars);mn=(-k9)%8
 if h9=="none"or container_mode=="padding_excluded":
  op=0
 else:
  op=mn
 sc=("".join(chars)+"="*op).encode()
 return sc,k9,op
def bk(sc,alphabet_mode):
 alphabet=pb if alphabet_mode=="hex"else pe
 try:
  text=sc.decode("ascii").upper()
 except Exception:
  return None
 rq=text.rstrip("=");op=len(text)-len(rq)
 if"="in rq:
  return None
 rem=len(rq)%8
 if rem not in pd:
  return None
 if op and(len(text)%8 or op!=pd[rem]):
  return None
 if any(c not in alphabet for c in rq):
  return None
 padded=rq+"="*((-len(rq))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iX(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,op=eL(payload,alphabet_mode,
  h9,container_mode)
 if label_mode=="lower_encoded":
  sc=sc.lower()
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"encoded_data_chars":8*k9,
  "padding_chars":8*op,"encoded_line_crlfs":8*len(eol)*on,
  "footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bk(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"base32",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,len(sc),len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("padding_count",op),(
  "text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"base32_text":text,"base32_data":payload,"base32_encoded":
  sc}
_B16="0123456789ABCDEF";ki="0123456789abcdef"
def eK(payload,alphabet_mode,h9,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  sc="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  sc=" ".join(pairs)
 elif alphabet_mode=="colon":
  sc=":".join(pairs)
 elif alphabet_mode=="0x":
  sc="".join("0x"+p for p in pairs)
 else:
  sc="".join(pairs)
 raw=sc.encode()
 return raw,len(raw),0
def bj(sc,alphabet_mode):
 try:
  text=sc.decode("ascii")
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
 alphabet=ki if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def iW(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,op=eK(payload,alphabet_mode,
  h9,container_mode)
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"encoded_data_chars":8*k9,
  "padding_chars":8*op,"encoded_line_crlfs":8*len(eol)*on,
  "footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bj(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"base16",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,len(sc),len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("padding_count",op),(
  "text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"base16_text":text,"base16_data":payload,"base16_encoded":
  sc}
def eR(payload,alphabet_mode):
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
def eQ(payload,alphabet_mode,h9,container_mode):
 groups=eR(payload,alphabet_mode)
 if alphabet_mode=="space":
  sc=b" ".join(groups)
 else:
  sc=b"".join(groups)
 return sc,len(sc),0
def bp(sc,alphabet_mode):
 try:
  text=sc.decode("ascii")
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
   if eR(raw,"primary")[0].decode()!=group:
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
def i2(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jF="<~";jy="~>"
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,op=eQ(payload,alphabet_mode,
  h9,container_mode)
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"encoded_data_chars":8*k9,
  "padding_chars":8*op,"encoded_line_crlfs":8*len(eol)*on,
  "footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bp(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"base85",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,len(sc),len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("padding_count",op),(
  "text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"base85_text":text,"base85_data":payload,"base85_encoded":
  sc}
pf=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
iz=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
iA=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def c9(alphabet_mode):
 if alphabet_mode=="flickr":
  return iz
 if alphabet_mode=="ripple":
  return iA
 return pf
def eN(payload,alphabet_mode,h9,container_mode):
 alpha=c9(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 j8="".join(reversed(digits));sc=alpha[0]*zeros+j8
 if alphabet_mode=="space":
  groups=[sc[i:i+8]for i in range(0,len(sc),8)];sc=" ".join(groups)
 raw=sc.encode()
 return raw,len(raw)-zeros,zeros
def bm(sc,alphabet_mode):
 try:
  text=sc.decode("ascii")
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
 alpha=c9(alphabet_mode)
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
def iZ(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,op=eN(payload,alphabet_mode,
  h9,container_mode)
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"encoded_data_chars":8*k9,
  "padding_chars":8*op,"encoded_line_crlfs":8*len(eol)*on,
  "footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bm(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"base58",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,len(sc),len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("padding_count",op),(
  "text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"base58_text":text,"base58_data":payload,"base58_encoded":
  sc}
gH=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
km=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kl=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def da(alphabet_mode):
 if alphabet_mode=="upper":
  return km
 if alphabet_mode=="lower":
  return kl
 return gH
def eO(payload,alphabet_mode,h9,container_mode):
 alpha=da(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 j8="".join(reversed(digits));sc=alpha[0]*zeros+j8
 if alphabet_mode=="space":
  groups=[sc[i:i+8]for i in range(0,len(sc),8)];sc=" ".join(groups)
 raw=sc.encode()
 return raw,len(raw)-zeros,zeros
def bn(sc,alphabet_mode):
 try:
  text=sc.decode("ascii")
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
 alpha=da(alphabet_mode)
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
def i0(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,op=eO(payload,alphabet_mode,
  h9,container_mode)
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"encoded_data_chars":8*k9,
  "padding_chars":8*op,"encoded_line_crlfs":8*len(eol)*on,
  "footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bn(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"base62",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,len(sc),len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("padding_count",op),(
  "text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"base62_text":text,"base62_data":payload,"base62_encoded":
  sc}
kj=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def eM(payload,alphabet_mode,h9,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kj[d]for d in digits);i+=2
 lE=len(chars);il=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kj[d]for d in digits);il=2
 sc="".join(chars)
 if alphabet_mode=="space":
  groups=[sc[j:j+8]for j in range(0,len(sc),8)];sc=" ".join(groups)
  if groups:
   lE+=len(groups)-1
 raw=sc.encode()
 return raw,lE,il
def bl(sc,alphabet_mode):
 try:
  text=sc.decode("ascii")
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
 if any(c not in kj for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[kj.index(c)for c in text];raw=bytearray()
 qe=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qe,3):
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
def iY(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,op=eM(payload,alphabet_mode,
  h9,container_mode)
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"full_pair_chars":8*k9,
  "final_single_byte_chars":8*op,"encoded_line_crlfs":8*len(eol)*
  on,"footer":0 if qO else 8*len(jy),"footer_crlf":
  0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bl(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"base45",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,sc.count(b" "),len(jx),len
  (jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("final_single_byte_chars",
  op),("space_chars",sc.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"base45_text":text,"space_chars":sc.count(b" "),
  "base45_data":payload,"base45_encoded":sc}
kq=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def iQ(payload,alphabet_mode,h9,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 op=(-len(data))%4;padded=data+bytes(op);chars=[]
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
  chars.extend(kq[d]for d in digits)
 sc="".join(chars)
 if alphabet_mode=="space":
  groups=[sc[j:j+8]for j in range(0,len(sc),8)];sc=" ".join(groups)
 raw=sc.encode()
 return raw,len(raw),op
def bX(sc,alphabet_mode):
 try:
  text=sc.decode("ascii")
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
 if any(c not in kq for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[kq.index(c)for c in text];raw=bytearray()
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
def rG(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,op=iQ(payload,alphabet_mode,
  h9,container_mode)
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"encoded_chars":8*k9,
  "encoded_line_crlfs":8*len(eol)*on,"footer":0 if qO else 8
  *len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bX(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)<lm:
   ok=False
  if any(ia[lm:]):
   ok=False
  ia=ia[:lm]
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"z85",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,sc.count(b" "),len(jx),len
  (jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("zero_pad_bytes",op),
  ("space_chars",sc.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"z85_text":text,"space_chars":sc.count(b" "),
  "z85_data":payload,"z85_encoded":sc}
fA=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fD(mode):
 if mode=="rev_alpha":
  return fA[::-1]
 return fA
def b5(data,mode):
 alpha=fD(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eS(payload,alphabet_mode,h9,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 sc,stats=b5(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[sc[j:j+8]for j in range(0,len(sc),8)];sc=" ".join(groups)
 raw=sc.encode()
 return raw,len(raw),stats
def bq(sc,alphabet_mode):
 try:
  text=sc.decode("ascii")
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
 alpha=fD(alphabet_mode)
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
 back=bytes(raw);again,_stats=b5(back,alphabet_mode)
 if again!=text:
  return None
 return back
def i3(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats=eS(payload,alphabet_mode,
  h9,container_mode)
 (rT,rU,pair_count,final_n,final_b,op)=stats
 if line_size:
  lines=[sc[i:i+line_size]for i in range(0,len(sc),line_size)]
 else:
  lines=[sc]if sc else[]
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=b"".join(line+eol for line in lines)
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"encoded_chars":8*k9,
  "encoded_line_crlfs":8*len(eol)*on,"footer":0 if qO else 8
  *len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  if not eol:
   hJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=on:
    ok=False
   hJ=b"".join(rows)
  if hJ!=sc:
   ok=False
  ia=bq(hJ,alphabet_mode)
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"base91",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),len(sc),op,byte_pad,
  len(text),k9,on,sc.count(b" "),len(jx),len
  (jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",len(sc)),("final_flush_chars",
  op),("space_chars",sc.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rT),("chunk14_count",rU),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,len(sc),op,k9)
  ,"trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"base91_text":text,"space_chars":sc.count(b" "),
  "base91_data":payload,"base91_encoded":sc}
def iM(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=iM(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mZ(data,i,cur,limit,mode):
 b=data[i];ln=iM(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def e1(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mZ(data,i,len(cur),limit,mode)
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
def kI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e1(data,alphabet_mode,line_size,eol)
def dX(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nY):
   return None
  pR=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rY=row[:-1]
   else:
    rY=row
   if rY[-1:]in(b" ",b"\t"):
    return None
   pR.append(rY)
 else:
  pR=[];pos=0
  for j,ln in enumerate(nY):
   rY=body[pos:pos+ln]
   if len(rY)!=ln:
    return None
   pos+=ln
   if j<len(nY)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rY[-1:]in(b" ",b"\t"):
    return None
   pR.append(rY)
  if pos!=len(body):
   return None
 if[len(c)for c in pR]!=nY:
  return None
 text=b"".join(pR)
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
 back=bytes(out);again,_c,_s,_l=e1(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sV(seq,line_size=76,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=kI(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"literal_chars":8*n0,"escaped_triplets"
  :24*nE,"literal_space_tab":8*jL,"escaped_space_tab":24*
  jn,"soft_breaks":8*op,"soft_break_crlfs":8*len(eol)*
  op,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qO
  else 8*len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=dX(hJ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"qp",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("soft_breaks",op),(
  "literal_space_tab",jL),("text_bytes",len(text)),(
  "literal_count",n0),("escaped_count",nE),(
  "escaped_space_tab",jn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"qp_text":text,"space_chars":jL,"qp_data":payload,
  "qp_encoded":sc}
ko=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
pk=set(b"!$&'()*+,;=")
def gV(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in ko:
  return True
 if mode=="subdelims"and byte in pk:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kH(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gV(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dW(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kH(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 op=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],op,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def iL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dW(data,alphabet_mode,line_size,eol)
def dh(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nY):
   return None
  pR=rows
 else:
  pR=[];pos=0
  for ln in nY:
   rY=body[pos:pos+ln]
   if len(rY)!=ln:
    return None
   pos+=ln;pR.append(rY)
  if pos!=len(body):
   return None
 if[len(c)for c in pR]!=nY:
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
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
  elif gV(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def q0(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=iL(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"literal_chars":8*n0,"percent_triplets"
  :24*nE,"line_crlfs":8*len(eol)*op,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qO else 8*len(jy),
  "footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=dh(hJ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1)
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"pct",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "space_count",jL),("text_bytes",len(text)),("literal_count",
  n0),("escaped_count",nE),("plus_count",jn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"pct_text":text,"space_chars":jL,"pct_data":
  payload,"pct_encoded":sc}
def gY(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gX(data,mode):
 offset=gY(mode)
 return"".join(chr(offset+byte)for byte in data)
def e0(data,mode):
 mapped=gX(data,mode)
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
def di(data,mode,line_size,eol):
 raw=e0(data,mode);mapped=gX(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qQ=len(mapped)-basic
 sn=raw.count(b"-");hL=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qQ,sn,hL,op,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return di(data,alphabet_mode,line_size,eol)
def cy(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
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
 offset=gY(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=di(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ow(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=gW(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"punycode_body_chars":8*(k9-
  jL),"delimiter_hyphens":8*jL,"line_crlfs":8*len(eol)*
  op,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qO
  else 8*len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=cy(hJ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"puny",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "delimiter_hyphens",jL),("text_bytes",len(text)),(
  "basic_count",n0),("nonbasic_count",nE),(
  "first_hyphen_pos",jn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"puny_text":text,"hyphen_chars":jL,"puny_data":
  payload,"puny_encoded":sc}
def g9(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def g8(data,mode):
 offset=g9(mode)
 return"".join(chr(offset+byte)for byte in data)
rL=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def g5(ch,mode):
 if mode=="optional":
  return ch in rL
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def g7(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rL:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rL and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def e6(data,mode):
 mapped=g8(data,mode)
 if mode=="optional":
  return g7(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kM(raw,mode):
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
def dp(data,mode,line_size,eol):
 raw=e6(data,mode);mapped=g8(data,mode)
 direct=sum(1 for ch in mapped if g5(ch,mode));tb=len(mapped)-direct
 starts,terms=kM(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tb,len(starts),starts[0]if starts else-1,op,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def g6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dp(data,alphabet_mode,line_size,eol)
def cE(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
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
 offset=g9(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dp(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oX(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=g6(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"utf7_body_chars":8*(k9-jL-
  mE),"shift_starts":8*jL,"shift_terminators":8*
  mE,"line_crlfs":8*len(eol)*op,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qO else 8*len(jy),
  "footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=cE(hJ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"utf7",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "shift_starts",jL),("text_bytes",len(text)),("direct_count",
  n0),("shifted_count",nE),("first_shift_pos",jn),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mE),("shift_start_positions",oL),(
  "shift_terminator_positions",rw))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"utf7_text":text,"shift_chars":jL,"utf7_data":
  payload,"utf7_encoded":sc}
def g4(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def g3(byte,mode):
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
def e5(data,mode):
 return"".join(g3(byte,mode)for byte in data).encode("ascii")
def kL(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nO=0;i=0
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
    nO+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 m7=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-m7-u_count-nO
 return(m7,u_count,esc,first,nO,tuple(dist),other)
def do(data,mode,line_size,eol):
 raw=e5(data,mode)
 (m7,u_count,esc,first,nO,dist,other)=kL(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(m7,u_count,esc,first,op,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nO,
  dist,other)
 return body,encoded_chars,stats,lines
def g2(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return do(data,alphabet_mode,line_size,eol)
def cD(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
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
 back=bytes(out);again,_c,_s,_l=do(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oV(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=g2(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"backslash_chars":8*n0,"u_chars":8*
  nE,"hex_digit_chars":8*mE,"other_body_chars":8*rw,
  "line_crlfs":8*len(eol)*op,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=cD(hJ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"uesc",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("backslash_count"
  ,n0),("u_count",nE),("first_escape_pos",jn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mE),("hex_digit_distribution",oL),(
  "other_body_chars",rw))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"uesc_text":text,"escape_chars":jL,"uesc_data":
  payload,"uesc_encoded":sc}
def gP(byte,mode):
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
def eX(data,mode):
 return"".join(gP(byte,mode)for byte in data).encode("ascii")
def fJ(mode):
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
def kA(raw,mode):
 dist=[0]*16;ent=0;first= -1;nO=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fJ(mode);i=0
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
     nO+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nO-semi
 return(amp,hash_count,ent,first,nO,tuple(dist),other,x_count,semi
  )
def df(data,mode,line_size,eol):
 raw=eX(data,mode)
 (amp,hash_count,ent,first,nO,dist,other,x_count,semi)=kA(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,op,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nO,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return df(data,alphabet_mode,line_size,eol)
def cv(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fJ(mode)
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
 back=bytes(out);again,_c,_s,_l=df(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nN(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=gO(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,x_count,
  mv)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"ampersand_chars":8*n0,"hash_chars":8*
  nE,"x_chars":8*x_count,"hex_digit_chars":8*mE,
  "semicolon_chars":8*mv,"other_body_chars":8*rw,
  "line_crlfs":8*len(eol)*op,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=cv(hJ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"hent",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "entity_count",jL),("text_bytes",len(text)),("ampersand_count"
  ,n0),("hash_count",nE),("first_entity_pos",jn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mE),("hex_digit_distribution",oL),(
  "other_body_chars",rw),("x_count",x_count),("semicolon_count",
  mv),("body_chars",k9))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"hent_text":text,"entity_chars":jL,"hent_data":
  payload,"hent_encoded":sc}
def iG(byte,mode):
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
def fE(data,mode):
 return"".join(iG(byte,mode)for byte in data).encode("ascii")
def gN(mode):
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
def mV(raw,mode):
 dist=[0]*16;ent=0;first= -1;nO=0;m7=0;ss=0;space=0
 pat=gN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);m7+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));ss+=lead
   for c in digits:
    nO+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-m7-nO-space
 return(m7,ss,ent,first,nO,tuple(dist),other,space,
  nO-ss)
def dO(data,mode,line_size,eol):
 raw=fE(data,mode)
 (m7,ss,ent,first,nO,dist,other,space,rb)=mV(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(m7,ss,ent,first,op,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nO,
  dist,other,space,rb)
 return body,encoded_chars,stats,lines
def iF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dO(data,alphabet_mode,line_size,eol)
def dc(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gN(mode)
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
 back=bytes(out);again,_c,_s,_l=dO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pV(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=iF(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,x_count,
  mv)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"backslash_chars":8*n0,
  "leading_zero_hex_digit_chars":8*nE,"other_hex_digit_chars":8*
  mv,"space_chars":8*x_count,"other_body_chars":8*rw,
  "line_crlfs":8*len(eol)*op,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=dc(hJ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"css",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("backslash_count"
  ,n0),("leading_zero_hex_digit_count",nE),(
  "first_escape_pos",jn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mE),(
  "hex_digit_distribution",oL),("other_body_chars",rw),(
  "space_count",x_count),("other_hex_digit_count",mv),(
  "body_chars",k9))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"css_text":text,"escape_chars":jL,"css_data":
  payload,"css_encoded":sc}
def kE(byte,mode):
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
def gS(data,mode):
 return"".join(kE(byte,mode)for byte in data).encode("ascii")
def iJ(mode):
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
def py(raw,mode):
 dist=[0]*16;ent=0;first= -1;nO=0;m7=0;u_count=0;brace=0;nG=0
 pat=iJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);m7+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nG+=1
   for c in digits:
    nO+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-m7-u_count-brace-nO
 return(m7,u_count,ent,first,nO,tuple(dist),other,brace,
  nG)
def eY(data,mode,line_size,eol):
 raw=gS(data,mode)
 (m7,u_count,ent,first,nO,dist,other,brace,nG)=py(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(m7,u_count,ent,first,op,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nO,
  dist,other,brace,nG)
 return body,encoded_chars,stats,lines
def kD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eY(data,alphabet_mode,line_size,eol)
def dU(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=iJ(mode)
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
 back=bytes(out);again,_c,_s,_l=eY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sq(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=kD(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,x_count,
  mv)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"backslash_chars":8*n0,"u_chars":8*
  nE,"brace_chars":8*x_count,"hex_digit_chars":8*mE,
  "other_body_chars":8*rw,"line_crlfs":8*len(eol)*op,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qO else 8*
  len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=dU(hJ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"js",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("backslash_count"
  ,n0),("u_count",nE),("first_escape_pos",jn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mE),("hex_digit_distribution",oL),(
  "other_body_chars",rw),("brace_count",x_count),(
  "first_hex_digit_one_count",mv),("body_chars",k9))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"js_text":text,"escape_chars":jL,"js_data":payload
  ,"js_encoded":sc}
def fQ(byte,mode):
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
def d6(data,mode):
 return"".join(fQ(byte,mode)for byte in data).encode("ascii")
def e3(mode):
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
def iN(raw,mode):
 dist=[0]*16;ent=0;first= -1;nO=0;m7=0;x_count=0;brace=0;nG=0
 pat=e3(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);m7+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nG+=1
   for c in digits:
    nO+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-m7-x_count-brace-nO
 return(m7,x_count,ent,first,nO,tuple(dist),other,brace,
  nG)
def cA(data,mode,line_size,eol):
 raw=d6(data,mode)
 (m7,x_count,ent,first,nO,dist,other,brace,nG)=iN(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(m7,x_count,ent,first,op,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nO,
  dist,other,brace,nG)
 return body,encoded_chars,stats,lines
def fP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cA(data,alphabet_mode,line_size,eol)
def cf(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e3(mode)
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
 back=bytes(out);again,_c,_s,_l=cA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mr(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=fP(payload,alphabet_mode,
  line_size,eol)
 (n0,nE,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,x_count,
  mv)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"backslash_chars":8*n0,"x_chars":8*
  nE,"brace_chars":8*x_count,"hex_digit_chars":8*mE,
  "other_body_chars":8*rw,"line_crlfs":8*len(eol)*op,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qO else 8*
  len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=cf(hJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"regex",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("backslash_count"
  ,n0),("x_count",nE),("first_escape_pos",jn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mE),("hex_digit_distribution",oL),(
  "other_body_chars",rw),("brace_count",x_count),(
  "first_hex_digit_one_count",mv),("body_chars",k9))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"regex_text":text,"escape_chars":jL,"regex_data":
  payload,"regex_encoded":sc}
eG={}
def rJ(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gG(packed_bytes,n,coder="lzma2",ol="identifiers",bcj
 =False,jp=False,files=1,folders=None,ga=None,
 hM=None):
 if folders is None:
  folders=1;ga=[packed_bytes];hM=[n]
 pack=(1+rJ(0)+rJ(folders)+1+sum(rJ(x)for x in
  ga)+1+1+4*folders+1)
 if coder=="lzma1":
  hx=1+3+rJ(5)+5
 elif coder=="copy":
  hx=1+1
 else:
  hx=1+1+rJ(1)+1
 if bcj:
  hx+=1+4
 unpack=(1+1+rJ(folders)+1+folders*(rJ(2 if bcj else 1)+
  hx)+1+sum(rJ(x)for x in hM)+(rJ(n)if bcj
  else 0)+1+1+4*folders+1)
 if ol=="none":
  name_prop=0;name_bytes=0
 elif ol=="x":
  name_bytes=4;name_prop=1+rJ(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rJ(1+24*files)+1+24*files
 lx=(1+rJ(files)+name_prop+(32 if jp else 0)+1)
 total=1+1+pack+unpack+1+lx+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":lx,
  "name_bytes":name_bytes,"name_prop":name_prop}
def j5(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kc=False,q8=4,coder="lzma2",
 container_mode="primary",ol="identifiers",solid=None,bcj=False,
 jp=False):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 wlit=max(1,ne(v))if v else 0
 nx=chunk_size if coder=="lzma2"else max(1,n)
 k1=[seq[i:i+nx]for i in range(0,n,nx)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dI=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;eo=0;h8=0
 packed_bits=0;k8=0;decoded=[];ok=True;ga=[]
 for ci,chunk in enumerate(k1):
  base=ci*nx;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;jD=0;counts["uncompressed_chunk"]+=1
   k8+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    k8))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;h8+=pad;packed_bits+=payload+pad
   ga.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,jD,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=kG(chunk,i,window,max_len,overlap,kc)
   hH=ell<min_match
   if lazy and not hH and i+1<m:
    p6,_dn=kG(chunk,i+1,window,max_len,overlap,kc)
    if p6>=ell+1:
     hH=True
   if hH:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if q8>0 else[];tokens=[];mF=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qr=ne(ell)
    if q8>0 and arg in ring:
     slot=ring.index(arg);charge=4+qr;tkind="rep_match"
    else:
     slot= -1;charge=20+qr;tkind="explicit_match"
    if q8>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[q8:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mF+=charge
  if coder=="lzma1":
   choice="lzma";jD=0;payload=mF+32;pad=(-payload)%8;s8=0
   reset="lzma1"
  else:
   hY=mF+32;qE=(-hY)%8;fy=m*wlit
   mI=(-fy)%8
   if 48+hY+qE<=24+fy+mI:
    choice="lzma"
   else:
    choice="uncompressed"
   s8=(24+fy+mI-(48+hY+qE))
   if choice=="lzma":
    jD=48;payload=hY;pad=qE;reset="dict+state+props"
   else:
    jD=24;payload=fy;pad=mI;reset="uncompressed"
    s8= -s8
  chunk_headers+=jD;h8+=pad;packed_bits+=jD+payload+pad
  ga.append((jD+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jD,payload,pad,s8))
  if choice=="lzma":
   dI+=mF;eo+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    k8+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,k8))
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
   uncomp_bits+=payload;k8+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    k8))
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
 if solid=="nonsolid"and len(k1)>1:
  end_control=8*len(k1)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gG(packed_bytes,n,coder=coder,ol=ol,bcj=
   bcj,jp=jp,files=files,folders=len(k1)or 1,
   ga=ga or[0],hM=[len(c)for c in
   k1]or[0])
 else:
  meta=gG(packed_bytes,n,coder=coder,ol=ol,bcj=
   bcj,jp=jp,files=files)
 signature=256;gk=8*meta["bytes"]
 if container_mode=="encoded_header":
  sk=meta["bytes"];gd=24+8*sk+8
  enc=gG(gd//8,sk);nA=1+enc["pack"]+enc["unpack"]+1
  gk=8*nA+gd
  meta=dict(meta,bytes=nA,encoded_header_packed=gd)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gk=0
 elif container_mode=="no_container":
  signature=0;gk=0
 gz=dI+uncomp_bits
 split={"signature":signature,"metadata":gk,"chunk_headers":
  chunk_headers,"tokens":gz,"end_marker":eo,
  "padding":h8,"end_control":end_control}
 total=sum(split.values());payload=gz+eo;header=total-payload
 fixed=total-gz
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(k1),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eG={}
def fS(byte,mode):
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
def d7(data,mode):
 return"".join(fS(byte,mode)for byte in data).encode("ascii")
def e4(mode):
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
def iO(raw,mode):
 dist=[0]*16;ent=0;first= -1;nO=0;dollar=0;quote=0;m7=0;u_count=0
 zero=0;one=0;pat=e4(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);m7+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nO+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-m7-u_count-zero-one-nO
 return(dollar,quote,m7,u_count,zero,one,ent,first,nO,tuple
  (dist),other)
def cB(data,mode,line_size,eol):
 raw=d7(data,mode)
 (dollar,quote,m7,u_count,zero,one,ent,first,nO,dist,other)\
  =iO(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,m7,u_count,zero,one,ent,first,op,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nO,dist,other)
 return body,encoded_chars,stats,lines
def fR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cB(data,alphabet_mode,line_size,eol)
def cg(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e4(mode)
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
 back=bytes(out);again,_c,_s,_l=cB(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mz(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=fR(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,n0,u_count,zero_count,one_count,
  jL,jn,op,ky,max_line_len,mean_line_len
  ,mE,oL,rw)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*n0,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mE,"other_body_chars":8*rw,"line_crlfs":8*len(eol)*
  op,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qO
  else 8*len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=cg(hJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"shell",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",n0)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mE),(
  "hex_digit_distribution",oL),("other_body_chars",rw),(
  "body_chars",k9))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"shell_text":text,"escape_chars":jL,"shell_data":
  payload,"shell_encoded":sc}
gJ=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fN(byte,mode):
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
def dV(data,mode):
 return"".join(fN(byte,mode)for byte in data).encode("ascii")
def eZ(mode):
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
def iK(raw,mode):
 mk=mode in gJ;dist=[0]*(8 if mk else 16);ent=0;first= -1
 dollar=0;quote=0;m7=0;u_count=0;x_count=0;jQ=0;nO=0
 pat=eZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);m7+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mk:
    jQ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nO+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-m7-u_count-x_count-jQ-nO
 return(dollar,quote,m7,u_count,x_count,jQ,ent,first,
  nO,tuple(dist),other)
def cx(data,mode,line_size,eol):
 raw=dV(data,mode)
 (dollar,quote,m7,u_count,x_count,jQ,ent,first,nO,
  dist,other)=iK(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fN(byte,mode).encode("ascii")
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
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,m7,u_count,x_count,jQ,ent,first,
  op,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nO,dist,other)
 return body,encoded_chars,stats,lines
def fM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cx(data,alphabet_mode,line_size,eol)
def b9(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eZ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gJ:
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
 back=bytes(out);again,_c,_s,_l=cx(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mj(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=fM(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,n0,u_count,x_count,octal_digit_count,
  jL,jn,op,ky,max_line_len,mean_line_len
  ,mE,oL,rw)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*n0,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mE,"other_body_chars":8*rw,"line_crlfs":8*len(eol)*
  op,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qO
  else 8*len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=b9(hJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"octal",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",n0)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jn),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mE),("digit_distribution",oL),("other_body_chars",
  rw),("body_chars",k9))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"octal_text":text,"escape_chars":jL,"octal_data":
  payload,"octal_encoded":sc}
c8=("octalesc",)
def iI(byte,mode):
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
def fK(data,mode):
 return"".join(iI(byte,mode)for byte in data).encode("ascii")
def gQ(mode):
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
def mX(raw,mode):
 mk=mode in c8;dist=[0]*(8 if mk else 16);ent=0
 first= -1;dollar=0;quote=0;m7=0;u_count=0;x_count=0;jQ=0;nO=0
 pat=gQ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);m7+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mk:
    jQ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nO+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-m7-u_count-x_count-jQ-nO
 return(dollar,quote,m7,u_count,x_count,jQ,ent,first,
  nO,tuple(dist),other)
def dS(data,mode,line_size,eol):
 raw=fK(data,mode)
 (dollar,quote,m7,u_count,x_count,jQ,ent,first,nO,
  dist,other)=mX(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=iI(byte,mode).encode("ascii")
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
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,m7,u_count,x_count,jQ,ent,first,
  op,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nO,dist,other)
 return body,encoded_chars,stats,lines
def iH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dS(data,alphabet_mode,line_size,eol)
def dg(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gQ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in c8:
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
 back=bytes(out);again,_c,_s,_l=dS(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qh(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=iH(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,n0,u_count,x_count,octal_digit_count,
  jL,jn,op,ky,max_line_len,mean_line_len
  ,mE,oL,rw)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*n0,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mE,"other_body_chars":8*rw,"line_crlfs":8*len(eol)*
  op,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qO
  else 8*len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=dg(hJ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"hex",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",n0)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jn),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mE),("digit_distribution",oL),("other_body_chars",
  rw),("body_chars",k9))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"hex_text":text,"escape_chars":jL,"hex_data":
  payload,"hex_encoded":sc}
fB=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bM=("octalesc",)
def eV(byte,mode):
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
def db(data,mode):
 return"".join(eV(byte,mode)for byte in data).encode("ascii")
def dM(mode):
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
def eT(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gL(raw,mode):
 i7=mode in fB;mk=mode in bM
 if i7:
  dist=[0]*2
 elif mk:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;m7=0;zero_count=0;x_count=0
 jQ=0;nO=0;hp=0;pat=dM(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eT(m,mode);b_count+=token.count(98)
   m7+=token.count(92);x_count+=token.count(120)
   if i7:
    hp+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mk:
    jQ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nO+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-m7-zero_count-x_count-jQ\
  -nO
 return(b_count,one_count,m7,zero_count,x_count,jQ,ent,
  first,nO,tuple(dist),other,hp)
def b6(data,mode,line_size,eol):
 raw=db(data,mode)
 (b_count,one_count,m7,zero_count,x_count,jQ,ent,first,
  nO,dist,other,hp)=gL(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eV(byte,mode).encode("ascii")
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
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,m7,zero_count,x_count,jQ,ent,
  first,op,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nO,dist,other,hp)
 return body,encoded_chars,stats,lines
def eU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b6(data,alphabet_mode,line_size,eol)
def bN(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dM(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eT(m,mode)
   if mode in fB:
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
 back=bytes(out);again,_c,_s,_l=b6(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def i6(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=eU(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,n0,zero_count,x_count,octal_digit_count,
  jL,jn,op,ky,max_line_len,mean_line_len
  ,mE,oL,rw,binary_digit_count)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*n0,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mE,"other_body_chars":8*rw,
  "line_crlfs":8*len(eol)*op,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qO else 8*len(jy),"footer_crlf":0 if
  qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=bN(hJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"binary",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",n0),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mE),(
  "digit_distribution",oL),("other_body_chars",rw),(
  "body_chars",k9),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"binary_text":text,"escape_chars":jL,"binary_data"
  :payload,"binary_encoded":sc}
eC=("primary","boundary","check","minimal","chrprint")
by=("primary","boundary","check","minimal","chrprint",
 "dent")
bt=("binesc",);bz=("octalesc",)
def dR(byte,mode):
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
def ct(data,mode):
 return"".join(dR(byte,mode)for byte in data).encode("ascii"
  )
def dd(mode):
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
def dP(m,mode):
 return m.group(1)
def fF(raw,mode):
 hD=mode in by;i7=mode in bt
 mk=mode in bz
 if hD:
  dist=[0]*10
 elif i7:
  dist=[0]*2
 elif mk:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;m7=0;binary_digit_count=0
 x_count=0;jQ=0;nO=0;pat=dd(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dP(m,mode);d_count+=token.count(100)
   m7+=token.count(92);x_count+=token.count(120)
   if hD:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif i7:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mk:
    jQ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nO+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-m7-binary_digit_count-x_count\
  -jQ-nO
 total_digit_count=decimal_digit_count+binary_digit_count+jQ+nO
 return(d_count,decimal_digit_count,m7,binary_digit_count,x_count,
  jQ,ent,first,nO,tuple(dist),other,total_digit_count)
def bO(data,mode,line_size,eol):
 raw=ct(data,mode)
 (d_count,decimal_digit_count,m7,binary_digit_count,x_count,
  jQ,ent,first,nO,dist,other,total_digit_count)=fF(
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
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,m7,binary_digit_count,x_count,
  jQ,ent,first,op,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nO,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bO(data,alphabet_mode,line_size,eol)
def bE(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dd(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dP(m,mode)
   if mode in eC:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bt:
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
 back=bytes(out);again,_c,_s,_l=bO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hC(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=dQ(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,n0,binary_digit_count,x_count,
  octal_digit_count,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,
  total_digit_count)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*n0,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mE,"other_body_chars":8*
  rw,"line_crlfs":8*len(eol)*op,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qO else 8*len(jy),
  "footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=bE(hJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"decimal",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  n0),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jn),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mE),("digit_distribution",
  oL),("other_body_chars",rw),("body_chars",k9),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"decimal_text":text,"escape_chars":jL,
  "decimal_data":payload,"decimal_encoded":sc}
eJ=("primary","boundary","check","minimal","chrprint")
bC=("primary","boundary","check","minimal","chrprint")
bh=("descesc","dent");bv=("binesc",)
bD=("octalesc",)
def d8(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dm(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ea(byte,mode):
 if mode=="minimal":
  return"\\t"+dm(byte)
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
  return"\\t"+d8(byte)
 return"\\t"+d8(byte)
def cC(data,mode):
 return"".join(ea(byte,mode)for byte in data).encode("ascii"
  )
def dn(mode):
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
def cj(m,mode):
 return m.group(1)
def fU(raw,mode):
 it=mode in bC
 hD=mode in bh
 i7=mode in bv;mk=mode in bD
 if it:
  dist=[0]*3
 elif hD:
  dist=[0]*10
 elif i7:
  dist=[0]*2
 elif mk:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;m7=0;decimal_digit_count=0
 x_count=0;jQ=0;nO=0;pat=dn(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cj(m,mode)
   t_count+=token.count(116);m7+=token.count(92);x_count+=token.count(120)
   if it:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hD:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif i7:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mk:
    jQ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nO+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-m7-decimal_digit_count\
  -x_count-jQ-nO
 total_digit_count=ternary_digit_count+decimal_digit_count+jQ+nO
 return(t_count,ternary_digit_count,m7,decimal_digit_count,x_count
  ,jQ,ent,first,nO,tuple(dist),other,total_digit_count)
def bW(data,mode,line_size,eol):
 raw=cC(data,mode)
 (t_count,ternary_digit_count,m7,decimal_digit_count,x_count,
  jQ,ent,first,nO,dist,other,total_digit_count)=fU(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ea(byte,mode).encode("ascii")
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
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,m7,decimal_digit_count,x_count
  ,jQ,ent,first,op,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nO,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def d9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bW(data,alphabet_mode,line_size,eol)
def bJ(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dn(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cj(m,mode)
   if mode in eJ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bv:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bD:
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
 back=bytes(out);again,_c,_s,_l=bW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ir(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=d9(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,n0,decimal_digit_count,x_count,
  octal_digit_count,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,
  total_digit_count)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*n0,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mE,"other_body_chars":8*
  rw,"line_crlfs":8*len(eol)*op,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qO else 8*len(jy),
  "footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=bJ(hJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"ternary",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  n0),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jn),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mE),("digit_distribution",
  oL),("other_body_chars",rw),("body_chars",k9),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"ternary_text":text,"escape_chars":jL,
  "ternary_data":payload,"ternary_encoded":sc}
cr=("primary","boundary","check","minimal","chrprint")
a9=("primary","boundary","check","minimal",
 "chrprint")
a3=("ternesc",);a2=("descesc","dent")
a7=("binesc",);ba=("octalesc",)
def ca(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bT(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aX(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cd(byte,mode):
 if mode=="minimal":
  return"\\q"+bT(byte)
 if mode=="ternesc":
  return"\\t"+aX(byte)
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
  return"\\q"+ca(byte)
 return"\\q"+ca(byte)
def bH(data,mode):
 return"".join(cd(byte,mode)for byte in data).encode(
  "ascii")
def bU(mode):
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
def bx(m,mode):
 return m.group(1)
def dj(raw,mode):
 ew=mode in a9
 it=mode in a3
 hD=mode in a2
 i7=mode in a7
 mk=mode in ba
 if ew:
  dist=[0]*4
 elif it:
  dist=[0]*3
 elif hD:
  dist=[0]*10
 elif i7:
  dist=[0]*2
 elif mk:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;m7=0;ternary_digit_count=0
 x_count=0;jQ=0;nO=0;pat=bU(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bx(m,mode)
   q_count+=token.count(113);m7+=token.count(92);x_count+=token.count(120)
   if ew:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif it:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hD:
    for c in digits:
     dist[c-48]+=1
   elif i7:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mk:
    jQ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nO+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-m7-ternary_digit_count\
  -x_count-jQ-nO
 total_digit_count=quaternary_digit_count+ternary_digit_count+jQ\
  +nO
 return(q_count,quaternary_digit_count,m7,ternary_digit_count,
  x_count,jQ,ent,first,nO,tuple(dist),other,
  total_digit_count)
def bs(data,mode,line_size,eol):
 raw=bH(data,mode)
 (q_count,quaternary_digit_count,m7,ternary_digit_count,x_count,
  jQ,ent,first,nO,dist,other,total_digit_count)=dj(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cd(byte,mode).encode("ascii")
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
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,m7,ternary_digit_count,
  x_count,jQ,ent,first,op,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nO,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cb(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bs(data,alphabet_mode,line_size,eol)
def bc(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bU(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bx(m,mode)
   if mode in cr:
    value=int(digits,4)
   elif mode in a3:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a7:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in ba:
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
 back=bytes(out);again,_c,_s,_l=bs(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ev(seq,line_size=64,alphabet_mode="primary",h9
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=cb(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,n0,ternary_digit_count,x_count,
  octal_digit_count,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,
  total_digit_count)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*n0,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mE,
  "other_body_chars":8*rw,"line_crlfs":8*len(eol)*op,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qO else 8*
  len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=bc(hJ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"quaternary",data_mode,n,8*len(jE),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  n0),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jn),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mE),("digit_distribution",
  oL),("other_body_chars",rw),("body_chars",k9),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"quaternary_text":text,"escape_chars":jL,
  "quaternary_data":payload,"quaternary_encoded":sc}
eH=("primary","boundary","check","minimal","chrprint")
bA=("primary","boundary","check","minimal","chrprint")
a4=("quatesc",);bg=("ternesc",)
bf=("descesc","dent");bu=("binesc",)
bB=("octalesc",)
def dY(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dk(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aY(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def be(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def d0(byte,mode):
 if mode=="minimal":
  return"\\5"+dk(byte)
 if mode=="quatesc":
  return"\\q"+aY(byte)
 if mode=="ternesc":
  return"\\t"+be(byte)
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
  return"\\5"+dY(byte)
 return"\\5"+dY(byte)
def cz(data,mode):
 return"".join(d0(byte,mode)for byte in data).encode("ascii"
  )
def dl(mode):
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
def ce(m,mode):
 return m.group(1)
def fO(raw,mode):
 ig=mode in bA
 ew=mode in a4
 it=mode in bg
 hD=mode in bf
 i7=mode in bu;mk=mode in bB
 if ig:
  dist=[0]*5
 elif ew:
  dist=[0]*4
 elif it:
  dist=[0]*3
 elif hD:
  dist=[0]*10
 elif i7:
  dist=[0]*2
 elif mk:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;m7=0
 quaternary_digit_count=0;x_count=0;jQ=0;nO=0
 pat=dl(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ce(m,mode)
   if ig:
    five_count+=token.count(53)
   m7+=token.count(92);x_count+=token.count(120)
   if ig:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ew:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif it:
    for c in digits:
     dist[c-48]+=1
   elif hD:
    for c in digits:
     dist[c-48]+=1
   elif i7:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mk:
    jQ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nO+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-m7-quaternary_digit_count\
  -x_count-jQ-nO
 total_digit_count=senary_digit_count+quaternary_digit_count+jQ+nO
 return(five_count,senary_digit_count,m7,quaternary_digit_count,
  x_count,jQ,ent,first,nO,tuple(dist),other,
  total_digit_count)
def bV(data,mode,line_size,eol):
 raw=cz(data,mode)
 (five_count,senary_digit_count,m7,quaternary_digit_count,x_count,
  jQ,ent,first,nO,dist,other,total_digit_count)=fO(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=d0(byte,mode).encode("ascii")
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
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,m7,quaternary_digit_count,
  x_count,jQ,ent,first,op,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nO,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dZ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bV(data,alphabet_mode,line_size,eol)
def bI(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dl(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ce(m,mode)
   if mode in eH:
    value=int(digits,5)
   elif mode in a4:
    value=int(digits,4)
   elif mode in bg:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bu:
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
 back=bytes(out);again,_c,_s,_l=bV(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ie(seq,line_size=64,alphabet_mode="primary",h9=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=dZ(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,n0,quaternary_digit_count,x_count,
  octal_digit_count,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,
  total_digit_count)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*n0,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mE,
  "other_body_chars":8*rw,"line_crlfs":8*len(eol)*op,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qO else 8*
  len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=bI(hJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"quinary",data_mode,n,8*len(jE),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",n0),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jn),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mE),("digit_distribution",oL),("other_body_chars",
  rw),("body_chars",k9),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"quinary_text":text,"escape_chars":jL,
  "quinary_data":payload,"quinary_encoded":sc}
b4=("primary","boundary","check","minimal","chrprint")
a5=("primary","boundary","check","minimal",
 "chrprint")
af=("heptaicosesc",)
ar=("hexaicosesc",)
ah=("pentaicosesc",)
ab=("icositetresc",)
ag=("icositriesc",)
at=("icosididesc",)
au=("icosihenesc",)
aS=("icosaesc",);ap=("enneaesc",)
aB=("octaesc",)
aq=("heptaesc",)
aA=("hexaesc",)
av=("pentaesc",)
aw=("tetraesc",);aJ=("triesc",)
aH=("duoesc",);aN=("unesc",)
a0=("nonesc",);aM=("octesc",)
aI=("septesc",);a1=("senesc",)
aT=("quinesc",);aC=("quatesc",)
aU=("ternesc",);aR=("descesc","dent")
aZ=("binesc",);a6=("octalesc",)
def bP(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQR"[v%28]);v//=28
 return"".join(reversed(out))
def bF(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJKLMNOPQR"[v%28]);v//=28
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQ"[v%27]);v//=27
 return"".join(reversed(out))
def ak(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOP"[v%26]);v//=26
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNO"[v%25]);v//=25
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMN"[v%24]);v//=24
 return"".join(reversed(out))
def ad(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLM"[v%23]);v//=23
 return"".join(reversed(out))
def al(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def am(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def aO(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def ay(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def aj(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def ax(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def an(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def ao(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def aG(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def aD(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def aL(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aV(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aK(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def aF(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aW(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aP(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def az(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aQ(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bR(byte,mode):
 if mode=="minimal":
  return"\\j"+bF(byte)
 if mode=="heptaicosesc":
  return"\\a"+ac(byte)
 if mode=="hexaicosesc":
  return"\\z"+ak(byte)
 if mode=="pentaicosesc":
  return"\\y"+ae(byte)
 if mode=="icositetresc":
  return"\\k"+aa(byte)
 if mode=="icositriesc":
  return"\\g"+ad(byte)
 if mode=="icosididesc":
  return"\\v"+al(byte)
 if mode=="icosihenesc":
  return"\\w"+am(byte)
 if mode=="icosaesc":
  return"\\i"+aO(byte)
 if mode=="enneaesc":
  return"\\n"+ai(byte)
 if mode=="octaesc":
  return"\\o"+ay(byte)
 if mode=="heptaesc":
  return"\\e"+aj(byte)
 if mode=="hexaesc":
  return"\\h"+ax(byte)
 if mode=="pentaesc":
  return"\\p"+an(byte)
 if mode=="tetraesc":
  return"\\q"+ao(byte)
 if mode=="triesc":
  return"\\t"+aG(byte)
 if mode=="duoesc":
  return"\\d"+aD(byte)
 if mode=="unesc":
  return"\\u"+aL(byte)
 if mode=="nonesc":
  return"\\9"+aV(byte)
 if mode=="octesc":
  return"\\8"+aK(byte)
 if mode=="septesc":
  return"\\7"+aF(byte)
 if mode=="senesc":
  return"\\6"+aW(byte)
 if mode=="quinesc":
  return"\\5"+aP(byte)
 if mode=="quatesc":
  return"\\q"+az(byte)
 if mode=="ternesc":
  return"\\t"+aQ(byte)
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
  return"\\j"+bP(byte)
 return"\\j"+bP(byte)
def bw(data,mode):
 return"".join(bR(byte,mode)for byte in data).encode(
  "ascii")
def bG(mode):
 if mode=="minimal":
  return re.compile(
   rb"\\j(0|[1-9ABCDEFGHIJKLMNOPQR][0-9ABCDEFGHIJKLMNOPQR]{0,1})")
 if mode=="heptaicosesc":
  return re.compile(rb"\\a([0-9ABCDEFGHIJKLMNOPQ]{2})")
 if mode=="hexaicosesc":
  return re.compile(rb"\\z([0-9ABCDEFGHIJKLMNOP]{2})")
 if mode=="pentaicosesc":
  return re.compile(rb"\\y([0-9ABCDEFGHIJKLMNO]{2})")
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
 return re.compile(rb"\\j([0-9ABCDEFGHIJKLMNOPQR]{2})")
def br(m,mode):
 return m.group(1)
def cw(raw,mode):
 dC=mode in a5
 cS=mode in af
 dw=mode in ar
 c4=mode in ah
 b2=mode in ab
 cW=mode in ag
 dy=mode in at
 dz=mode in au
 hQ=mode in aS
 dr=mode in ap
 es=mode in aB
 du=mode in aq
 eq=mode in aA
 dE=mode in av
 dH=mode in aw
 fv=mode in aJ
 ff=mode in aH
 gC=mode in aN
 jP=mode in a0
 gm=mode in aM
 fr=mode in aI
 j2=mode in a1
 ig=mode in aT
 ew=mode in aC
 it=mode in aU
 hD=mode in aR
 i7=mode in aZ
 mk=mode in a6
 if dC:
  dist=[0]*28
 elif cS:
  dist=[0]*27
 elif dw:
  dist=[0]*26
 elif c4:
  dist=[0]*25
 elif b2:
  dist=[0]*24
 elif cW:
  dist=[0]*23
 elif dy:
  dist=[0]*22
 elif dz:
  dist=[0]*21
 elif hQ:
  dist=[0]*20
 elif dr:
  dist=[0]*19
 elif es:
  dist=[0]*18
 elif du:
  dist=[0]*17
 elif eq:
  dist=[0]*16
 elif dE:
  dist=[0]*15
 elif dH:
  dist=[0]*14
 elif fv:
  dist=[0]*13
 elif ff:
  dist=[0]*12
 elif gC:
  dist=[0]*11
 elif jP:
  dist=[0]*9
 elif gm:
  dist=[0]*8
 elif fr:
  dist=[0]*7
 elif j2:
  dist=[0]*6
 elif ig:
  dist=[0]*5
 elif ew:
  dist=[0]*4
 elif it:
  dist=[0]*3
 elif hD:
  dist=[0]*10
 elif i7:
  dist=[0]*2
 elif mk:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;j_count=0;octaicosary_digit_count=0;m7=0
 heptaicosary_digit_count=0;x_count=0;jQ=0;nO=0
 pat=bG(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=br(m,mode)
   if dC:
    j_count+=token.count(106)
   m7+=token.count(92);x_count+=token.count(120)
   if dC:
    octaicosary_digit_count+=len(digits)
    for c in digits:
     dist[27 if c==82 else 26 if c==81 else 25 if c==80 else 24 if c==79
      else 23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cS:
    heptaicosary_digit_count+=len(digits)
    for c in digits:
     dist[26 if c==81 else 25 if c==80 else 24 if c==79 else 23 if c==78
      else 22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dw:
    for c in digits:
     dist[25 if c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77
      else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif c4:
    for c in digits:
     dist[24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if c==76
      else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif b2:
    for c in digits:
     dist[23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cW:
    for c in digits:
     dist[22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dy:
    for c in digits:
     dist[21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dz:
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif hQ:
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dr:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif es:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif du:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eq:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dE:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dH:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif fv:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif ff:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif gC:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif jP:
    for c in digits:
     dist[c-48]+=1
   elif gm:
    for c in digits:
     dist[c-48]+=1
   elif fr:
    for c in digits:
     dist[c-48]+=1
   elif j2:
    for c in digits:
     dist[c-48]+=1
   elif ig:
    for c in digits:
     dist[c-48]+=1
   elif ew:
    for c in digits:
     dist[c-48]+=1
   elif it:
    for c in digits:
     dist[c-48]+=1
   elif hD:
    for c in digits:
     dist[c-48]+=1
   elif i7:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mk:
    jQ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nO+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-j_count-octaicosary_digit_count-m7-heptaicosary_digit_count\
  -x_count-jQ-nO
 total_digit_count=octaicosary_digit_count+heptaicosary_digit_count+jQ\
  +nO
 return(j_count,octaicosary_digit_count,m7,
  heptaicosary_digit_count,x_count,jQ,ent,first,nO,tuple(
  dist),other,total_digit_count)
def bb(data,mode,line_size,eol):
 raw=bw(data,mode)
 (j_count,octaicosary_digit_count,m7,heptaicosary_digit_count,
  x_count,jQ,ent,first,nO,dist,other,total_digit_count)=cw(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bR(byte,mode).encode("ascii")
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
 op=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(j_count,octaicosary_digit_count,m7,
  heptaicosary_digit_count,x_count,jQ,ent,first,op,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nO,dist,other,total_digit_count)
 return body,encoded_chars,stats,lines
def bQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bb(data,alphabet_mode,line_size,eol)
def a8(body,mode,line_size,eol,nY):
 if not body:
  return b""if not nY else None
 pR=[];pos=0
 for idx,ln in enumerate(nY):
  rY=body[pos:pos+ln]
  if len(rY)!=ln:
   return None
  pos+=ln;pR.append(rY)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pR:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pR)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bG(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=br(m,mode)
   if mode in b4:
    value=int(digits,28)
   elif mode in af:
    value=int(digits,27)
   elif mode in ar:
    value=int(digits,26)
   elif mode in ah:
    value=int(digits,25)
   elif mode in ab:
    value=int(digits,24)
   elif mode in ag:
    value=int(digits,23)
   elif mode in at:
    value=int(digits,22)
   elif mode in au:
    value=int(digits,21)
   elif mode in aS:
    value=int(digits,20)
   elif mode in ap:
    value=int(digits,19)
   elif mode in aB:
    value=int(digits,18)
   elif mode in aq:
    value=int(digits,17)
   elif mode in aA:
    value=int(digits,16)
   elif mode in av:
    value=int(digits,15)
   elif mode in aw:
    value=int(digits,14)
   elif mode in aJ:
    value=int(digits,13)
   elif mode in aH:
    value=int(digits,12)
   elif mode in aN:
    value=int(digits,11)
   elif mode in a0:
    value=int(digits,9)
   elif mode in aM:
    value=int(digits,8)
   elif mode in aI:
    value=int(digits,7)
   elif mode in a1:
    value=int(digits,6)
   elif mode in aT:
    value=int(digits,5)
   elif mode in aC:
    value=int(digits,4)
   elif mode in aU:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aZ:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a6:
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
 back=bytes(out);again,_c,_s,_l=bb(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dB(seq,line_size=64,alphabet_mode="primary",
 h9="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g0(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ne(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oO=(data_bits+7)//8;data_bytes=dict_bytes+oO
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oO*8-data_bits)).to_bytes(oO,"big")if oO else b""
  else:
   sym=bytes(oO)
  payload=dictionary+sym;byte_pad=oO*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jF=(f"-----begin {member_name}-----")
  jy=(f"-----end {member_name}-----")
 else:
  jF=(f"-----BEGIN {member_name}-----")
  jy=(f"-----END {member_name}-----")
 jE=jF.encode()+eol;jx=jy.encode()+eol
 sc,k9,stats,lines=bQ(payload,alphabet_mode
  ,line_size,eol)
 (j_count,octaicosary_digit_count,n0,heptaicosary_digit_count,
  x_count,octal_digit_count,jL,jn,op,ky,
  max_line_len,mean_line_len,mE,oL,rw,
  total_digit_count)=stats
 on=len(lines)
 qO=container_mode in("no_header_footer","header_footer_excluded")
 lC=b""if qO else jE
 lD=b""if qO else jx;body=sc+(eol if lines else b"")
 text=lC+body+lD
 split={"header":0 if qO else 8*len(jF),"header_crlf":0 if
  qO else 8*len(eol),"j_chars":8*j_count,"octaicosary_digit_chars":
  8*octaicosary_digit_count,"backslash_chars":8*n0,
  "heptaicosary_digit_chars":8*heptaicosary_digit_count,"x_chars":8*
  x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mE,"other_body_chars":8*rw,"line_crlfs":8*len(eol)*
  op,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qO
  else 8*len(jy),"footer_crlf":0 if qO else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ib=data_bits;jD=total-ib;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qO:
   if not raw.startswith(jE):
    ok=False
   raw=raw[len(jE):]
   if not raw.endswith(jx):
    ok=False
   raw=raw[:len(raw)-len(jx)]if jx else raw
  hJ=raw
  if hJ!=body:
   ok=False
  ia=a8(hJ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if ia is None:
   ok=False;ia=b""
  lm=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ia)!=lm:
   ok=False
  if alphabet_mode=="check":
   if len(ia)<4:
    ok=False;ia=b""
   else:
    body,chk=(ia[:-4],ia[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ia=body
  if ia!=payload:
   ok=False
  if len(ia)!=data_bytes:
   ok=False
  fork=ia
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fu=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fu-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jD/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jD\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ot=((0,n,"icosididary",data_mode,n,8*len(jE),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jF,member_name,line_size,alphabet_mode,line_size,
  data_bytes,on,len(jE),k9,op,byte_pad,len
  (text),k9,on,jL,len(jx),len(
  jx),len(text),line_size,data_mode,len(jE),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jF.encode()),tuple(jy.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jE)),("data_bytes",data_bytes),("lines",
  on),("encoded_chars",k9),("line_breaks",op),(
  "escape_count",jL),("text_bytes",len(text)),("j_count",j_count
  ),("octaicosary_digit_count",octaicosary_digit_count),(
  "backslase_count",n0),("heptaicosary_digit_count",
  heptaicosary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jn),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mE),("digit_distribution",oL),("other_body_chars",
  rw),("body_chars",k9),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jD,"preamble":jD,
  "payload":ib,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ot,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*op,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jD,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+op,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+op,"archive_pad_bytes":op,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(on,k9,op,k9),
  "trailer_hex":(tuple(jx),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jE),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jE),"main_block":len
  (jE),"file_block":len(jE),"archive_block_bytes":len(
  jE)+len(jx),"dir_offset":len(jE),
  "dir_length":on,"offsets":(len(jE),),"header_bytes":
  jE,"octaicosary_text":text,"escape_chars":jL,
  "octaicosary_data":payload,"octaicosary_encoded":sc}
def b3(ids):
 key=tuple(ids)
 if key in eG:
  return eG[key]
 result=aE(list(ids));eG[key]=result
 return result
def aE(ids):
 freq=jz(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dF(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=dB(ids)
 cn=float(dB(ids,alphabet_mode=
  "heptaicosesc")["total"])
 cT=float(dB(ids,alphabet_mode="hexaicosesc"
  )["total"])
 cq=float(dB(ids,alphabet_mode=
  "pentaicosesc")["total"])
 bL=float(dB(ids,alphabet_mode=
  "icositetresc")["total"])
 co=float(dB(ids,alphabet_mode=
  "icositriesc")["total"])
 cU=float(dB(ids,alphabet_mode="icosididesc"
  )["total"])
 cV=float(dB(ids,alphabet_mode="icosihenesc"
  )["total"])
 ge=float(dB(ids,alphabet_mode="icosaesc")[
  "total"])
 cK=float(dB(ids,alphabet_mode="enneaesc")[
  "total"])
 dD=float(dB(ids,alphabet_mode="octaesc")[
  "total"])
 cR=float(dB(ids,alphabet_mode="heptaesc")[
  "total"])
 dv=float(dB(ids,alphabet_mode="hexaesc")[
  "total"])
 cZ=float(dB(ids,alphabet_mode="pentaesc")[
  "total"])
 c6=float(dB(ids,alphabet_mode="tetraesc")[
  "total"])
 ey=float(dB(ids,alphabet_mode="triesc")[
  "total"])
 ek=float(dB(ids,alphabet_mode="duoesc")[
  "total"])
 fz=float(dB(ids,alphabet_mode="unesc")["total"
  ])
 h5=float(dB(ids,alphabet_mode="nonesc")["total"]
  )
 fk=float(dB(ids,alphabet_mode="octesc")[
  "total"])
 ex=float(dB(ids,alphabet_mode="septesc")[
  "total"])
 ii=float(dB(ids,alphabet_mode="senesc")["total"]
  )
 gp=float(ie(ids)["total"])
 dG=float(ev(ids)["total"])
 gy=float(ir(ids)["total"])
 fZ=float(hC(ids)["total"])
 hr=float(i6(ids)["total"])
 nP=float(qh(ids)["total"]);jR=float(mj(ids)["total"])
 j7=float(mz(ids)["total"])
 jV=float(mr(ids)["total"]);qm=float(sq(ids)["total"])
 no=float(pV(ids)["total"]);lL=float(nN(ids)["total"])
 mH=float(oV(ids)["total"]);mL=float(oX(ids)["total"])
 mp=float(ow(ids)["total"]);os=float(q0(ids)["total"])
 q4=float(sV(ids)["total"]);hn=float(i3(ids)["total"])
 o3=float(rG(ids)["total"])
 hh=float(iY(ids)["total"])
 hk=float(i0(ids)["total"])
 hj=float(iZ(ids)["total"])
 hm=float(i2(ids)["total"])
 hf=float(iW(ids)["total"])
 hg=float(iX(ids)["total"])
 hl=float(i1(ids)["total"])
 mP=float(o2(ids)["total"]);o1=float(rE(ids)["total"])
 oY=float(rB(ids)["total"]);nR=float(qj(ids)["total"])
 nQ=float(qi(ids)["total"]);nL=float(qf(ids)["total"])
 oZ=float(rC(ids)["total"]);oq=float(qZ(ids)["total"])
 o8=float(rI(ids)["total"]);m5=float(pG(ids)["total"])
 nX=float(qu(ids)["total"]);m6=float(pH(ids)["total"])
 nd=float(pN(ids)["total"]);oA=float(q5(ids)["total"])
 pF=float(rQ(ids)["total"]);k7=float(nn(ids)["total"])
 oR=float(rv(ids)["total"])
 ij=float(j5(ids)["total"])
 o6=float(rH(ids)["total"]);mQ=float(o7(ids)["total"])
 lF=float(nM(ids)["total"]);rF=float(ts(ids)["total"])
 jc=float(kU(ids)["total"]);oc=float(qH(ids)["total"])
 e7=float(fV(ids,0.5)[0])if n else 0.0
 jN=float(l0(ids)["total"])
 l3=float(oa(ids)["total"]);lY=float(n7(ids)["total"])
 n6=float(qD(ids)["total"]);lZ=float(n8(ids)["total"])
 n9=float(qF(ids)["total"])
 im=float(ka(ids)["total"])
 n5=float(qA(ids)["total"]);mR=float(o9(ids)["total"])
 ht=float(jb(ids)["total"])
 f0=float(hE(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];r9=ld(ids)
 pm_c=sQ(ids);gol=jB(ids);rans_c=oz(ids);tans_c=oQ(ids)
 nW,_,_=hP(freq)
 lM=float(sum(f*nW[x]for x,f in freq.items()))
 gv=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sr=n*h_bits;_,qC=sx(ids);bwt=pM(ids);ppm=q2(ids)
 ctw=pW(ids);rep=fp(ids);dmc=p3(ids)
 l4=float(ob(ids)["total"])
 h7=[("octaicosary",b_lz),("heptaicosary",cn),(
  "hexaicosary",cT),("pentaicosary",cq),(
  "icositetradary",bL),("icositridary",
  co),("icosididary",cU),("icosihenary",
  cV),("icosary",ge),("enneadecary",
  cK),("octodecary",dD),("heptadecary",
  cR),("hexadecary",dv),("pentadecary",
  cZ),("tetradecary",c6),("tridecary",
  ey),("duodecary",ek),("undecary",
  fz),("nonary",h5),("octonary",fk),(
  "septenary",ex),("senary",ii),("quinary",
  gp),("quaternary",dG),("ternary",gy
  ),("decimal",fZ),("binary",hr),("hex",nP),(
  "octal",jR),("shell",j7),("regex",jV),("js",
  qm),("css",no),("hent",lL),("uesc",mH),(
  "utf7",mL),("puny",mp),("pct",os),("qp",q4
  ),("base91",hn),("z85",o3),("base45",hh),(
  "base62",hk),("base58",hj),("base85",hm),
  ("base16",hf),("base32",hg),("base64",hl)
  ,("yenc",mP),("xxe",o1),("uue",oY),("hqx",
  nR),("hog",nQ),("grp",nL),("wad",oZ),("pak"
  ,oq),("zoo",o8),("arc",m5),("lha",nX),(
  "arj",m6),("cab",nd),("rar",oA),("ar",pF),(
  "cpio",k7),("tar",oR),("7z",ij),("zip",
  o6),("zlib",mQ),("gzip",lF),("xz",rF),(
  "bzip2",jc),("lzx",oc),("lznt1",jN),("lzrw",
  l3),("lzjb",lY),("lzf",n6),("lzma",lZ),(
  "lzo",n9),("snappy",im),("lz4",n5),("zstd",
  mR),("brotli",ht),("deflate",f0),("lzss",
  l4),("lzw",float(qG(ids)["total"])),("lz77",l4),(
  "adaptive_huffman",float(fW(ids))),("elias_delta",float(
  r9["totals"]["delta"])),("elias_gamma",float(r9["totals"][
  "gamma"])),("elias_omega",float(r9["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",lM),("shannon_length",gv),("fixed_length",
  float(n*ne(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",sr),("arithmetic_terminated",sr+2 if n
  else 0.0),("adaptive_arithmetic",e7),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",qC)]
 jf=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  h7)
 elems=core["elements"];counts=core["counts"];n2=counts.get("literal",0)
 rep_n=0;lq=0;tf=n2;hX=core["archive_blocks"]
 fx=core["extra_n"];rV=core["chunks"]
 def oN(vals):
  return(r12(sF(vals)),r12(oi(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sR(vals)))
 def ns(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def k2(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qw=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 su=sorted(qw,key=lambda r:(-r[1],repr(r[0])))[:10]
 lU=sorted(qw,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=ne(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mB=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "j_chars",split["j_chars"]),("octaicosary_digit_chars",split[
  "octaicosary_digit_chars"]),("backslash_chars",split["backslash_chars"]
  ),("heptaicosary_digit_chars",split["heptaicosary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 s8=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];jd=[e[6]for e in elems]
 go=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sr),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tf,n2,rep_n,lq,rV,
  hX,fx,n,r12(ratio(tf,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+lq,tf)),oN(ml_vals),oN(of_vals)
  ,oN(jd),ns(ml_vals),ns(of_vals),ns
  (core["rep_slots"]),ns([e[2]for e in elems]),mB,(core[
  "wlit"],core["chunk_size"],core["window"]),(rV,hX,
  fx),(tf,rV,n),tuple(su),tuple(lU),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  s8,k2((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),k2((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rV,rV),("header_block",hX,rV),(
  "extra_block",fx,rV),("token",tf,tf),(
  "literal",n2,tf),("rep_match",rep_n,tf),(
  "explicit_match",lq,tf),("match",rep_n+lq,tf)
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
 kd=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jT,prev=[],None
 for k in ks:
  pc=dB(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   r5=(0.0,)*6
  else:
   r5=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jT.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+r5);prev=vals
 cY=(go,jf,kd,tuple(
  jT))
 primary=per_token
 def ke(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=dB(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kV(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 iu=[ke("line_76",line_size=76),ke("line_72",
  line_size=72),ke("no_wrapping",line_size=0),ke(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),ke
  ("minimal_octaicosary",alphabet_mode="minimal"),ke(
  "heptaicosary_escape",alphabet_mode="heptaicosesc"),ke(
  "hexaicosary_escape",alphabet_mode="hexaicosesc"),ke(
  "pentaicosary_escape",alphabet_mode="pentaicosesc"),ke(
  "icositetradary_escape",alphabet_mode="icositetresc"),ke(
  "icositridary_escape",alphabet_mode="icositriesc"),ke(
  "icosididary_escape",alphabet_mode="icosididesc"),ke(
  "icosihenary_escape",alphabet_mode="icosihenesc"),ke(
  "icosary_escape",alphabet_mode="icosaesc"),ke(
  "enneadecary_escape",alphabet_mode="enneaesc"),ke(
  "octodecary_escape",alphabet_mode="octaesc"),ke(
  "heptadecary_escape",alphabet_mode="heptaesc"),ke(
  "hexadecary_escape",alphabet_mode="hexaesc"),ke(
  "pentadecary_escape",alphabet_mode="pentaesc"),ke(
  "tetradecary_escape",alphabet_mode="tetraesc"),ke(
  "tridecary_escape",alphabet_mode="triesc"),ke(
  "duodecary_escape",alphabet_mode="duoesc"),ke(
  "undecary_escape",alphabet_mode="unesc"),ke("nonary_escape",
  alphabet_mode="nonesc"),ke("octonary_escape",alphabet_mode=
  "octesc"),ke("septenary_escape",alphabet_mode="septesc"),
  ke("senary_escape",alphabet_mode="senesc"),ke(
  "quinary_escape",alphabet_mode="quinesc"),ke(
  "quaternary_escape",alphabet_mode="quatesc"),ke(
  "ternary_escape",alphabet_mode="ternesc"),ke("decimal_escape",
  alphabet_mode="descesc"),ke("decimal_entity",alphabet_mode=
  "dent"),ke("binary_escape",alphabet_mode="binesc"),ke
  ("hex_escape",alphabet_mode="hexesc"),ke("octal_escape",
  alphabet_mode="octalesc"),ke("shell_escape",alphabet_mode=
  "shellesc"),ke("regex_escape",alphabet_mode="regexesc"),
  ke("js_escape",alphabet_mode="jsesc"),ke("css_escape"
  ,alphabet_mode="cssesc"),ke("html_entity",alphabet_mode="hent"
  ),ke("chr_printable",alphabet_mode="chrprint"),ke(
  "checksum_double_sha256",alphabet_mode="check"),ke("lf",
  line_mode="lf"),ke("longer_label",label_mode="longer"),
  ke("no_header_footer",container_mode="no_header_footer"),
  ke("header_footer_excluded",container_mode=
  "header_footer_excluded"),ke("crlfs_excluded",container_mode=
  "crlfs_excluded"),ke("container_excluded",container_mode=
  "data_only"),ke("data_8bit",data_mode="byte8"),ke(
  "data_utf8_newline",data_mode="utf8"),ke("data_dictionary",
  data_mode="dictionary"),ke("reversed",list(reversed(ids))),
  ke("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),ke("hapax_removed",[x for x in ids if x not in hapax]),
  ke("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  iu.append(ke(f"cap_{cap_k}_overflow",kV(
   cap_k)))
 half=n//2
 sM=[ke("first_half",ids[:half]),ke("second_half",
  ids[half:]),ke("even_positions",ids[1::2]),ke(
  "odd_positions",ids[0::2])]
 if hapax:
  nw=g0(hapax)[0];p4=[x for x in ids if x!=nw]
 else:
  p4=list(ids)
 r7=[]
 for x in ids:
  r7.append(x)
  if x in hapax:
   r7.append(x)
 j3=[ke("drop_one_hapax_type",p4),ke(
  "duplicate_hapax",r7)]
 variants=(tuple(iu),tuple(sM),tuple(j3))
 sgt=ta(freq)if n else{"h":0.0,"p0":0.0}
 rn=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mt(freq)[0];katz_h=hR(freq)[0];jm_h=li(jm_qs(freqs))
 kn_h,mkn_h,_=lR(freq);wb_h,o0,_=mN(freq)
 se,rf,sd_b=ee(ids);huff_l=ratio(lM,n)
 oI=ratio(gv,n);sh=float(ne(v))if v>1 else 0.0
 iR=(fV(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qC,n)
 lz_c=len(lX(ids)["phrases"]);sz=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sS=ratio(sum(ppm["escape_counts"].values()),n)
 se=[("octaicosary",ratio(b_lz,n)*ln2),("heptaicosary",ratio(
  cn,n)*ln2),("hexaicosary",ratio(cT,n)*
  ln2),("pentaicosary",ratio(cq,n)*ln2),("icositetradary"
  ,ratio(bL,n)*ln2),("icositridary",ratio(
  co,n)*ln2),("icosididary",ratio(cU,n)*
  ln2),("icosihenary",ratio(cV,n)*ln2),("icosary",ratio(
  ge,n)*ln2),("enneadecary",ratio(cK,n)*ln2),(
  "octodecary",ratio(dD,n)*ln2),("heptadecary",ratio(
  cR,n)*ln2),("hexadecary",ratio(dv,n)*ln2),
  ("pentadecary",ratio(cZ,n)*ln2),("tetradecary",ratio(
  c6,n)*ln2),("tridecary",ratio(ey,n)*ln2),(
  "duodecary",ratio(ek,n)*ln2),("undecary",ratio(
  fz,n)*ln2),("nonary",ratio(h5,n)*ln2),("octonary"
  ,ratio(fk,n)*ln2),("septenary",ratio(ex,n)*ln2
  ),("senary",ratio(ii,n)*ln2),("quinary",ratio(gp,n
  )*ln2),("quaternary",ratio(dG,n)*ln2),("ternary",ratio(
  gy,n)*ln2),("decimal",ratio(fZ,n)*ln2),("binary",
  ratio(hr,n)*ln2),("hex",ratio(nP,n)*ln2),("octal",
  ratio(jR,n)*ln2),("shell",ratio(j7,n)*ln2),("regex",
  ratio(jV,n)*ln2),("js",ratio(qm,n)*ln2),("css",ratio(
  no,n)*ln2),("hent",ratio(lL,n)*ln2),("uesc",ratio(
  mH,n)*ln2),("utf7",ratio(mL,n)*ln2),("puny",ratio(
  mp,n)*ln2),("pct",ratio(os,n)*ln2),("qp",ratio(q4,
  n)*ln2),("base91",ratio(hn,n)*ln2),("z85",ratio(o3,n)*
  ln2),("base45",ratio(hh,n)*ln2),("base62",ratio(hk,
  n)*ln2),("base58",ratio(hj,n)*ln2),("base85",ratio(
  hm,n)*ln2),("base16",ratio(hf,n)*ln2),("base32",
  ratio(hg,n)*ln2),("base64",ratio(hl,n)*ln2),("yenc"
  ,ratio(mP,n)*ln2),("xxe",ratio(o1,n)*ln2),("uue",ratio(
  oY,n)*ln2),("hqx",ratio(nR,n)*ln2),("hog",ratio(nQ
  ,n)*ln2),("grp",ratio(nL,n)*ln2),("wad",ratio(oZ,n)*ln2),
  ("pak",ratio(oq,n)*ln2),("zoo",ratio(o8,n)*ln2),("arc",
  ratio(m5,n)*ln2),("lha",ratio(nX,n)*ln2),("arj",ratio(
  m6,n)*ln2),("cab",ratio(nd,n)*ln2),("rar",ratio(oA
  ,n)*ln2),("ar",ratio(pF,n)*ln2),("cpio",ratio(k7,n)*ln2),
  ("tar",ratio(oR,n)*ln2),("7z",ratio(ij,n)*ln2),("zip",
  ratio(o6,n)*ln2),("zlib",ratio(mQ,n)*ln2),("gzip",ratio(
  lF,n)*ln2),("xz",ratio(rF,n)*ln2),("bzip2",ratio(
  jc,n)*ln2),("lzx",ratio(oc,n)*ln2),("lznt1",ratio(
  jN,n)*ln2),("lzrw",ratio(l3,n)*ln2),("lzjb",ratio(
  lY,n)*ln2),("lzf",ratio(n6,n)*ln2),("lzma",ratio(
  lZ,n)*ln2),("lzo",ratio(n9,n)*ln2),("snappy",ratio(
  im,n)*ln2),("lz4",ratio(n5,n)*ln2),("zstd",ratio(
  mR,n)*ln2),("brotli",ratio(ht,n)*ln2),("deflate",
  ratio(f0,n)*ln2),("lzss",ratio(l4,n)*ln2),("lzw",
  ratio(qG(ids)["total"],n)*ln2),("lz77",ratio(l4,n)*ln2),(
  "adaptive_huffman",ratio(fW(ids),n)*ln2),("elias_delta",
  ratio(r9["totals"]["delta"],n)*ln2),("elias_gamma",ratio(r9[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(r9["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sS),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sz),(
  "huffman",huff_l*ln2),("shannon_length",oI*ln2),("fixed_length",
  sh*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sr+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  iR*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rn),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  o0),("perks",hF(freqs,ratio(1,v))[0]),("laplace",
  hF(freqs,1.0)[0]),("jeffreys",hF(freqs,0.5)[0]),(
  "wolpert_wolf",hF(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sK(freqs)["primary"])]+se
 mq={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 s9=sd_b/ln2;entropy_comp=[]
 for label,val in se:
  val_b=val if label in mq else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,s9)),r12(ratio(val_b-per_token,s9))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rf]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pX=np=r1=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pX+=ratio(count,v)
  np+=ratio(k*count,n)
  nJ=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);r1+=nJ
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qB=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qB
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pX),r12(np),r12(nJ),r12(r1),r12(qB),r12
   (cum_lz),r12(sF([occ_lengths[i]for i in idx])),r12(sF([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  r1+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sF([occ_lengths[i
  ]for i in gt_idx])),r12(sF([first_pos[x]for x in gt]))))
 nm=(h_bits,per_token)
 hG=g0(x for x,f in freq.items()if f>=3);per_id=[]
 sX,sW={},{}
 for ident in hG:
  f=freq[ident];p=ratio(f,n);oG= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sN=list(ids);sN.remove(ident)
  rz=[x for x in ids if x!=ident]
  def leave(seq):
   rl=jz(seq)
   hb=(dF(rl)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(dB(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,nm):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qT=leave(sN);typ,ry=leave(rz)
  sX[ident]=ry[1]-nm[1];sW[ident]=qT[1]-nm[1]
  kP=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(oG),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kP),r12(ratio(kP,b_lz)))+occ+typ)
 if hG:
  m8=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rR=[g0(x for x in hG if test(sX[x]))for
   test in m8]
  nz=sorted(hG,key=lambda x:(-freq[x],repr(x)))
  p5=sorted(hG,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sX[x]),r12(sW[x])
    )
  eligible=(len(hG),stats4([sX[x]for x in hG]),
   stats4([sW[x]for x in hG]),[(len(bd),bd)for bd in
   rR],[entry(x)for x in nz[:10]],[entry(x)for x in p5[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(oi(vals)),r12(sR(vals))]
  bands={"above_mean":g0(x for x,f in freq.items()if f*v>n),
   "at_mean":g0(x for x,f in freq.items()if f*v==n),
   "below_mean":g0(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"octaicosary":cY,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mG(ids):
 freq=jz(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def nt():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jj():
 out=[]
 for text in nt():
  out+=re.findall(r"analyze_results identifier-octaicosary-escape",text,
   flags=re.IGNORECASE)
 return out
def ej():
 return sum(len(re.findall(r"identifier-octaicosary-escape",t,flags=re.
  IGNORECASE))for t in nt())
def test_analyze_results_identifier_octaicosary_escape_total():
 ids=cX();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_octaicosary_escape_maximum():
 ids=cX()
 assert max(jz(ids).values())==EXPECTED_MAX_FREQUENCY
 assert he(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_octaicosary_escape_minimum():
 ids=cX()
 assert min(jz(ids).values())==EXPECTED_MIN_FREQUENCY
 assert he(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_octaicosary_escape_plugin():
 sU=b3(cX())
 assert sU["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_octaicosary_escape_primary():
 sU=b3(cX())
 assert sU["octaicosary"]==EXPECTED_OCTAICOSARY
 assert sU["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_OCTAICOSARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","j_chars",
  "octaicosary_digit_chars","backslash_chars","heptaicosary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==28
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_OCTAICOSARY[1])==107
 assert EXPECTED_OCTAICOSARY[1][0][0]=="octaicosary"
 assert EXPECTED_OCTAICOSARY[1][1][0]=="heptaicosary"
 assert EXPECTED_OCTAICOSARY[1][2][0]=="hexaicosary"
 assert EXPECTED_OCTAICOSARY[1][3][0]=="pentaicosary"
 assert EXPECTED_OCTAICOSARY[1][4][0]=="icositetradary"
 assert EXPECTED_OCTAICOSARY[1][5][0]=="icositridary"
 assert EXPECTED_OCTAICOSARY[1][6][0]=="icosididary"
 assert EXPECTED_OCTAICOSARY[1][7][0]=="icosihenary"
 assert EXPECTED_OCTAICOSARY[1][8][0]=="icosary"
 assert EXPECTED_OCTAICOSARY[1][9][0]=="enneadecary"
 assert EXPECTED_OCTAICOSARY[1][10][0]=="octodecary"
 assert EXPECTED_OCTAICOSARY[1][11][0]=="heptadecary"
 assert EXPECTED_OCTAICOSARY[1][12][0]=="hexadecary"
 assert EXPECTED_OCTAICOSARY[1][13][0]=="pentadecary"
 assert EXPECTED_OCTAICOSARY[1][14][0]=="tetradecary"
 assert EXPECTED_OCTAICOSARY[1][15][0]=="tridecary"
 assert EXPECTED_OCTAICOSARY[1][16][0]=="duodecary"
 assert EXPECTED_OCTAICOSARY[1][17][0]=="undecary"
 assert EXPECTED_OCTAICOSARY[1][18][0]=="nonary"
 assert EXPECTED_OCTAICOSARY[1][19][0]=="octonary"
 assert EXPECTED_OCTAICOSARY[1][20][0]=="septenary"
 assert EXPECTED_OCTAICOSARY[1][21][0]=="senary"
 assert EXPECTED_OCTAICOSARY[1][22][0]=="quinary"
 assert EXPECTED_OCTAICOSARY[1][23][0]=="quaternary"
 assert EXPECTED_OCTAICOSARY[1][24][0]=="ternary"
 assert EXPECTED_OCTAICOSARY[1][25][0]=="decimal"
 assert EXPECTED_OCTAICOSARY[1][26][0]=="binary"
 assert EXPECTED_OCTAICOSARY[1][27][0]=="hex"
 assert EXPECTED_OCTAICOSARY[1][28][0]=="octal"
 assert EXPECTED_OCTAICOSARY[1][29][0]=="shell"
 assert EXPECTED_OCTAICOSARY[1][30][0]=="regex"
 assert EXPECTED_OCTAICOSARY[1][31][0]=="js"
 assert EXPECTED_OCTAICOSARY[1][32][0]=="css"
 assert EXPECTED_OCTAICOSARY[1][33][0]=="hent"
 assert EXPECTED_OCTAICOSARY[1][34][0]=="uesc"
 assert EXPECTED_OCTAICOSARY[1][35][0]=="utf7"
 assert EXPECTED_OCTAICOSARY[1][36][0]=="puny"
 assert EXPECTED_OCTAICOSARY[1][37][0]=="pct"
 assert EXPECTED_OCTAICOSARY[1][38][0]=="qp"
 assert EXPECTED_OCTAICOSARY[1][39][0]=="base91"
 assert EXPECTED_OCTAICOSARY[1][40][0]=="z85"
 assert EXPECTED_OCTAICOSARY[1][41][0]=="base45"
 assert EXPECTED_OCTAICOSARY[1][42][0]=="base62"
 assert EXPECTED_OCTAICOSARY[1][43][0]=="base58"
 assert EXPECTED_OCTAICOSARY[1][44][0]=="base85"
 assert EXPECTED_OCTAICOSARY[1][45][0]=="base16"
 assert EXPECTED_OCTAICOSARY[1][46][0]=="base32"
 assert EXPECTED_OCTAICOSARY[1][47][0]=="base64"
 assert EXPECTED_OCTAICOSARY[1][48][0]=="yenc"
 assert EXPECTED_OCTAICOSARY[1][49][0]=="xxe"
 assert EXPECTED_OCTAICOSARY[1][50][0]=="uue"
 assert EXPECTED_OCTAICOSARY[1][51][0]=="hqx"
 assert EXPECTED_OCTAICOSARY[1][52][0]=="hog"
 assert EXPECTED_OCTAICOSARY[1][53][0]=="grp"
 assert EXPECTED_OCTAICOSARY[1][54][0]=="wad"
 assert EXPECTED_OCTAICOSARY[1][55][0]=="pak"
 assert EXPECTED_OCTAICOSARY[1][56][0]=="zoo"
 assert EXPECTED_OCTAICOSARY[1][57][0]=="arc"
 assert EXPECTED_OCTAICOSARY[1][58][0]=="lha"
 assert EXPECTED_OCTAICOSARY[1][59][0]=="arj"
 assert EXPECTED_OCTAICOSARY[1][60][0]=="cab"
 assert EXPECTED_OCTAICOSARY[1][61][0]=="rar"
 assert EXPECTED_OCTAICOSARY[1][62][0]=="ar"
 assert EXPECTED_OCTAICOSARY[1][63][0]=="cpio"
 assert EXPECTED_OCTAICOSARY[1][64][0]=="tar"
 assert EXPECTED_OCTAICOSARY[1][65][0]=="7z"
 assert EXPECTED_OCTAICOSARY[1][66][0]=="zip"
 assert EXPECTED_OCTAICOSARY[1][67][0]=="zlib"
 assert EXPECTED_OCTAICOSARY[1][68][0]=="gzip";assert prim[42][22][7][0]=="j_count"
 assert prim[42][22][8][0]=="octaicosary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="heptaicosary_digit_count"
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
 assert EXPECTED_OCTAICOSARY[1][69][0]=="xz"
 for row in EXPECTED_OCTAICOSARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_OCTAICOSARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_octaicosary_escape_prefix():
 rows=EXPECTED_OCTAICOSARY[3];prim=EXPECTED_OCTAICOSARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_octaicosary_escape_variants():
 sU=b3(cX())
 assert sU["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==57
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_octaicosary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_octaicosary_escape_comp():
 sU=b3(cX())
 assert sU["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==140
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["octaicosary",
  "heptaicosary","hexaicosary","pentaicosary","icositetradary",
  "icositridary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sU["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sU["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_octaicosary_escape_spectrum():
 sU=b3(cX())
 assert sU["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_octaicosary_escape_eligible():
 sU=b3(cX())
 assert sU["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_octaicosary_escape_elig_ids():
 pJ=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pJ+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pJ)==EXPECTED_ELIGIBLE[0]
 assert len(set(pJ))==len(pJ);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pJ);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_octaicosary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pL=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pL==sorted(pL)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_octaicosary_escape_summary():
 sU=b3(cX())
 assert sU["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_octaicosary_escape_bands():
 sU=b3(cX())
 assert sU["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_octaicosary_escape_top_shares():
 ids=cX();assert mG(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_octaicosary_escape_top10():
 freq=jz(cX())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_octaicosary_escape_bottom10():
 freq=jz(cX())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_octaicosary_escape_dist():
 freq=jz(cX())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_octaicosary_escape_probes():
 gamma=0.5772156649015328606;assert abs(r6(1)+gamma)<1e-9
 assert abs(rx(1)-math.pi**2/6)<1e-9;assert fh(5)=="00101"
 assert fd(5)=="01101";assert fm(4)=="101000"
 assert b8(1)==[0];assert b8(2)==[1]
 assert b8(3)==[0,0];assert b8(4)==[1,0]
 assert eb(0)==8
 assert bQ(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,
  0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0),0,0),[])
 assert bQ(b"\x00","primary",64,b"\r\n")[0]==b"\\j00"
 assert bQ(b"Hello","primary",64,b"\r\n")[0]==b"\\j2G\\j3H\\j3O"b"\\j3O\\j3R"
 assert bQ(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\j00\\j93"
 assert bQ(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\j0\\j1\\jA\\j93"
 assert bQ(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]==b"\\a00\\a9C"
 assert a8(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\a9D\r\n","heptaicosesc",64,b"\r\n",[
  4])is None
 assert bQ(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]==b"\\z00\\z9L"
 assert a8(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\z9M\r\n","hexaicosesc",64,b"\r\n",[4
  ])is None
 assert bQ(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]==b"\\y00\\yA5"
 assert a8(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\yA6\r\n","pentaicosesc",64,b"\r\n",[
  4])is None
 assert bQ(b"\x00\xff","icositetresc",64,b"\r\n")[0]==b"\\k00\\kAF"
 assert a8(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\kB0\r\n","icositetresc",64,b"\r\n",[
  4])is None
 assert bQ(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert a8(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\gB3\r\n","icositriesc",64,b"\r\n",[4
  ])is None
 assert bQ(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert a8(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\vBE\r\n","icosididesc",64,b"\r\n",[4
  ])is None
 assert bQ(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert a8(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\wC4\r\n","icosihenesc",64,b"\r\n",[4
  ])is None
 assert bQ(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert a8(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a8(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert bQ(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert a8(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a8(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert bQ(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert a8(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert a8(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bQ(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert a8(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a8(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert bQ(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert a8(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert a8(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bQ(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert a8(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\p121\r\n","pentaesc",64,b"\r\n",[5])is None
 assert bQ(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert a8(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert bQ(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert a8(b"\\t000\\t168\r\n","triesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a8(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bQ(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bQ(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bQ(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bQ(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bQ(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bQ(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bQ(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\j38\\j00"
 assert a8(b"\\j00\r\n","primary",64,b"\r\n",[4])==b"\x00"
 assert a8(b"\\j2G\\j3H\r\n","primary",64,b"\r\n",[
  8])==b"He"
 assert a8(b"\\j93\r\n","primary",64,b"\r\n",[4])==b"\xff"
 assert a8(b"\\j0a\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0b\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0c\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0d\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0e\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0f\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0g\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0h\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0i\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0j\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0k\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0l\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0m\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0n\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0o\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0p\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0q\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0r\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j94\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\jRR\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\j0S\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert a8(b"j00\r\n","primary",64,b"\r\n",[3])is None
 assert a8(b"\\j0\r\n","primary",64,b"\r\n",[3])is None
 assert a8(b"\\j0\\j1\\jA\\j93\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert a8(b"\\j00\r\n","minimal",64,b"\r\n",[4])is None
 assert a8(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a8(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert a8(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert a8(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert a8(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a8(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert a8(b"\\8000\\8377\r\n","octesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a8(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert a8(b"\\7000\\7513\r\n","septesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a8(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert a8(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert a8(b"\\t100111\r\n","ternesc",64,b"\r\n",[8
  ])is None
 assert bQ(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert a8(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bQ(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert a8(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert a8(b"Hi&<>$'\\j38\\j00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert a8(b"\\j00 \r\n","primary",64,b"\r\n",[5])is None
 assert a8(b"\\j00\t\r\n","primary",64,b"\r\n",[5])is None
 assert a8(b"\xff\\n00\r\n","primary",64,b"\r\n",[5
  ])is None
 nf=bQ(b"foob","check",64,b"\r\n")
 q6=a8(nf[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nf[3]])
 assert q6[:4]==b"foob";assert len(q6)==8
 single=dB(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["octaicosary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["octaicosary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("j_count",single["data_bytes"])
 assert single["fields"][8]==("octaicosary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("heptaicosary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=dB(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=dB(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qy=dB([f"x{i}"for i in range(70)]);assert qy["chunks"]==1
 assert qy["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"heptaicosesc"},{"alphabet_mode":"hexaicosesc"},{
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
  assert dB(seq,**kw)["decode_ok"]is True,kw
 assert ie(seq)["decode_ok"]is True
 assert ev(seq)["decode_ok"]is True
 assert ir(seq)["decode_ok"]is True
 assert mz(seq)["decode_ok"]is True
 assert mr(seq)["decode_ok"]is True;assert sq(seq)["decode_ok"]is True
 assert pV(seq)["decode_ok"]is True;assert nN(seq)["decode_ok"]is True
 assert ow(seq)["decode_ok"]is True;assert q0(seq)["decode_ok"]is True
 assert i3(seq)["decode_ok"]is True;assert rG(seq)["decode_ok"]is True
 assert iY(seq)["decode_ok"]is True
 assert iY(seq)["decode_ok"]is True
 assert i0(seq)["decode_ok"]is True;assert rC(seq)["decode_ok"]is True
 assert qZ(seq)["decode_ok"]is True;assert pG(seq)["decode_ok"]is True
 assert pH(seq)["decode_ok"]is True;assert pN(seq)["decode_ok"]is True
 assert q5(seq)["decode_ok"]is True;assert rQ(seq)["decode_ok"]is True
 assert nn(seq)["decode_ok"]is True
 assert j5(seq)["decode_ok"]is True;assert rH(seq)["decode_ok"]is True
 assert o7(seq)["decode_ok"]is True;assert nM(seq)["decode_ok"]is True
 assert ts(seq)["decode_ok"]is True;assert kU(seq)["decode_ok"]is True
 assert qH(seq)["decode_ok"]is True;assert l0(seq)["decode_ok"]is True
 assert n7(seq)["decode_ok"]is True;assert qD(seq)["decode_ok"]is True
 assert n8(seq)["decode_ok"]is True;assert qF(seq)["decode_ok"]is True
 assert ka(seq)["decode_ok"]is True;assert qA(seq)["decode_ok"]is True
 assert o9(seq)["decode_ok"]is True
 assert jb(seq)["decode_ok"]is True
 assert hE(seq)["decode_ok"]is True
 assert ob(seq)["decode_ok"]is True;assert rP(seq)["decode_ok"]is True
 assert fW(seq)==rP(seq)["total"];empty=b3([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["octaicosary"][3]==()
 q9=b3(["a"]*20);assert q9["eligible"][0]==1
 assert q9["plugin"][0]==0.0;assert q9["primary"]>0.0
 oj=["a","b","a","c","a","b"];mixed=b3(oj)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sQ(seq)["decode_ok"]is True
 assert jB(seq)["decode_ok"]is True
 assert oQ(seq)["decode_ok"]is True;assert oz(seq)["decode_ok"]is True
 assert ld(seq)["decode_ok"]is True;assert qG(seq)["decode_ok"]is True
def test_analyze_results_identifier_octaicosary_escape_first_last():
 ids=cX();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jj()==EXPECTED_DOC_ANCHORS
 assert ej()==EXPECTED_DOC_OCCURRENCES
