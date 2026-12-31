"""Static parity contract (#9224): scripts/analyze_results.py identifier-icositridary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_icositridary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_icositridary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_ICOSITRIDARY,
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
def cI():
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
def je(ids):
 return Counter(ids)
def gT(ids,target):
 return sorted(x for x,f in je(ids).items()if f==target)
def nX(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sj(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sx(vals):
 if not vals:
  return 0.0
 mu=sj(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sj(vals)),r12(nX(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dk(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rL(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def ra(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def so(freqs,n=None,v=None,js=None,nJ=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nJ is None:
  nJ=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nJ):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rL(big_a+1)-sum(((f+a)/big_a)*rL(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sf=rows[0]if rows else None
 for r in rows:
  if sf is None or r["w"]>sf["w"]:
   sf=r
 return{"rows":rows,"primary":primary,"map":sf,"n":n,"v":v}
h8=0.5772156649015328606
def db(k):
 pV=sum(1/j for j in range(1,k));psi_k= -h8+pV
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 p1=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*p1
def de(freq):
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
def dR(ids):
 freq=je(ids);n,v=len(ids),len(freq)
 kU=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jE=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kU],[(label,0.0)for label in
   jE],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dk(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 ss=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+db(f))for f in freq.
  values())
 pz=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pz*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qd=0.0
  for ident,f in freq.items():
   sF=dict(freq);sF[ident]-=1;qd+=(f/n)*dk(sF)
  nA=n*h-(n-1)*qd
 else:
  nA=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 rT=[("miller_madow",h+corr),("panzeri_treves",ss),(
  "grassberger",grassberger),("hausser_strimmer",de(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nA)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sM=sum(1 for f in freq.values()if f>10)
 rI=sum(1 for f in freq.values()if 2<=f<=10)
 kC=(sM+rI/theta if theta>0 else float(v))
 if pz>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pz*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pz+v1/pz*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jh=(v/pz if pz>0 else float(v))
 qU=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",kC),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jh),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return rT,qU,sd_b
def hk(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rL(big_a+1)-sum(((f+beta)/big_a)*rL(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gj(freqs,sG):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sG>=1:
  return 0.0
 return-sum((1-sG)*(f/n)*math.log((1-sG)*(f/n))for f in freqs)
def s6(freqs,sG,split):
 base=gj(freqs,sG)
 if sG>0 and split>0:
  return base+sG*math.log(split/sG)
 return base
def mq(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sG=v1/(n+v1)if n+v1>0 else 0.0
 return(gj(freqs,sG),s6(freqs,sG,v1),sG)
def kV(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def iY(ps,qs):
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
def kn_qs(freqs,pG=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pG*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pG,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def f1(freq):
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
 _,_,_,_,c1,c2,c3=f1(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lx(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kV(qs),kV(qms),lam
def hy(freq):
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
def lw(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kV(jm_qs(freqs)),hy(freq))
def p3(freq,oy=5,pG=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>oy for f in freqs];rJ=n if n_q is None else n_q
 qs=[(f-pG)/rJ if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sG=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sR=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sG/sR if sR else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kV(qs),"alpha":alpha,"r":sG,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hx(freq):
 raw=p3(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,oy=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>oy for f in freqs];rJ=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rJ if s and rJ else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kV(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def l7(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def e7(freq,kmax=10,ri=False,use_z=True,jP=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qy=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qy):
  q=qy[idx-1]if idx else 0;t=(qy[idx+1]if idx+1<len(qy)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qy if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jP is not None:
  b=jP;a=sj([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if ri else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sj(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def om(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sP(freq,kmax=10,ri=False,use_z=True,jP=None,
 sG=None,pG="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=e7(freq,kmax=kmax,ri=
  ri,use_z=use_z,jP=jP)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sG is None else sG
 def pS(k):
  if pG=="none":
   return float(k)
  if pG=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return om(k,b)
 fstars=[pS(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kV(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jM(freq):
 raw=sP(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dh(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hv(s7):
 items=sorted(s7.items())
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
def bQ(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hW(freq):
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
def d6(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hv(freq);h_bits=dk(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fB(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mR(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lD(seq):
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
def sb(seq,mp=None):
 parse=lD(seq);v=(len(set(seq))if mp is None else mp)
 literal=mR(max(v,1))
 bits=sum(mR(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mR(max(parse["dict_size"],1))
 return parse,float(bits)
def sc(seq):
 n=len(seq);freq=je(seq)
 h_bits=(dk(freq)/math.log(2)if n else 0.0);parse,bits=sb(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def md(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jK(seq):
 sent="__sentinel__";sz=set(seq)
 while sent in sz:
  sent+="_"
 return sent
def h3(ranks):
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
def b6(ranks):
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
def lT(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sL(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bR(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pr(seq,f9="first",qr=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=md)
 if f9=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=b6([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jK(seq);ext=seq+[sent]
  if f9=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=h3([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sL(last)
 if qr is not None:
  hI=list(qr)
 elif sent is not None:
  hI=[sent]+alphabet
 else:
  hI=alphabet
 mtf=lT(last,hI)
 h_mtf_bits=bR(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bR(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 mX=[];idx=primary_index
 for _ in range(m):
  mX.append(last[idx]);idx=lf[idx]
 sE=mX[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sE==ext,}
def qI(seq,nW=2,method="C",mm=True,qo=None):
 seq=list(seq);n=len(seq);s1=len(set(seq))
 s3=(s1 if qo is None else qo)
 contexts={o:{}for o in range(nW+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jy=None
  for order in range(nW,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rF=contexts[order].get(ctx)
   if not rF:
    escape_counts[order]+=1
    continue
   total=sum(rF.values());distinct=len(rF);c=rF.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jy=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jy is None:
   jy= -1;prob*=(1/s3 if s3>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jy)
  if mm or jy<0:
   top=nW
  else:
   top=jy
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rF=contexts[order].setdefault(ctx,Counter());rF[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nK(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pC(seq,nV=2,alpha=0.5,prior=0.5,ku=None):
 seq=list(seq);n=len(seq);s1=len(set(seq))
 s0=(s1 if ku is None else ku);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sn(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nV,t)+1)]
  for ctx in path:
   sn(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*s0)if s0>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jF=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if s0>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*s0))
  mU=None;mT=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nV:
    new_pw=node["log_pe"]
   else:
    if mU is not None:
     node["sum_child"]+=(mT-mU)
    new_pw=nK(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mU,mT=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jF;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qv(node,depth,nV=2,prior=0.5):
 if depth==nV:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jC(seq,tie="min_repr",kM="overlap",oy=2,cap=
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
  if kM=="nonoverlap":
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
  if best<oy:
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
def fJ(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fJ(a,rules)+fJ(b,rules)
def e4(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jC(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mR(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pI(seq,alpha0=0.5,oy=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def n0(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[n0(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  b7=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=oy and(not guard or b7>st["tc"][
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
def oa(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gG(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def o0(freq,m,alloc="primary"):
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
def oc(seq,m=None,alloc="primary",eO="asc",rX=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=je(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if eO=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gG(freq)
 q=o0(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 n2=(list(range(n))if rX else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in n2:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rN=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rN+math.log2(x_final)
 else:
  total_bits=float(8*(rN+flush))
 stack=list(emitted);dstate=x_final;decoded=[];q3=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   q3[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=q3[slot]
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
 pO=list(reversed(seq))if rX else list(seq)
 decode_ok=bool(ok and decoded==pO)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rN,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rN-len
  (stack),"decoded":decoded}
def gH(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def ow(seq,table_l=None,alloc="primary",eO="asc",
 rX=False,end_state=None,hZ=None,spread=2654435761):
 seq=list(seq);freq=je(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if eO=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gG(freq)
 q=o0(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gH(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 n2=(list(range(n))if rX else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in n2:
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
 initial=cur;rN=sum(nb_by_pos)
 if hZ is None:
  hZ=r_bits
 total_bits=float(hZ+rN)if n else 0.0;stack=list(emitted)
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
 pO=list(reversed(seq))if rX else list(seq)
 decode_ok=bool(ok and decoded==pO and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rN,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rN if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fS(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fR(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fS(m)
 return q+1+(b-1 if rem<cutoff else b)
def d4(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fS(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def f6(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gG(freq)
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
def jg(ids,ob="freq_desc",rW=None,unary="zeros_one"):
 ids=list(ids);freq=je(ids);order=f6(ids,freq,ob)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rW is not None:
  m_star=rW
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fR(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fR(r,m_star)for r in occ_ranks]
 codewords={x:d4(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fS(m_star);ok=True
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
def dY(v):
 return 2*(v.bit_length()-1)+1
def dX(v):
 fl=v.bit_length()-1
 return dY(fl+1)+fl
def dZ(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fN(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def eX(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def eT(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return eX(fl+1)+suffix
def e1(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def b8(v):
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
def fa(v):
 return"0"*(v-1)+"1"
h7=(("delta",eT,dX),("gamma",
 eX,dY),("omega",e1,dZ)
 ,("fibonacci",b8,fN),("unary",fa,
 lambda v:v))
def fm(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fk(bits,pos):
 head,pos=fm(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fn(bits,pos):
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
ee={"delta":fk,"gamma":fm,"omega":
 fn}
def kS(ids,ob="freq_desc",offset=0):
 ids=list(ids);freq=je(ids);order=f6(ids,freq,ob)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in h7:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=ee[label](bits,pos)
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
def l0(freq,limit=10,nB=False,q6=False,
 eY=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mR(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gG(freq);rank={x:i for i,x in enumerate(asc)}
 def sS(x):
  return-rank[x]if q6 else rank[x]
 sT=[(freq[x],0,sS(x),x)for x in asc]
 sT.sort(key=lambda t:(t[0],t[1],t[2]))
 if eY:
  queue=sorted(sT,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sT)
 for _level in range(used,1,-1):
  qD=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qD.append((a[0]+b[0],1,len(qD),(a,b)))
  merged=sT+qD
  merged.sort(key=lambda t:(t[0],-t[1]if nB else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sv(ids,limit=10,**kw):
 ids=list(ids);freq=je(ids)
 lengths,feasible,used=l0(freq,limit,**kw);codewords={}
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
oQ="\uffffNYT"
def oZ(counts,distinct,lV,jl,fW):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fW is not None:
   weight=counts.get(x,0)+(fW or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jl:
  heap.append((lV,0,oQ,len(distinct),("leaf",oQ)))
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
def j6(seq,bitstring,distinct,width,lu,lV,
 l6,fW):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  r3=(l6 or fW is not None or len(counts)<v)
  root,_paths,rt=oZ(counts,distinct,lV,r3,
   fW)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==oQ:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(lu):
    return False,pos,len(bitstring)-pos
   symbol=lu[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rv(seq,lV=1.0,l6=False,jm="id_asc",
 jV=False,gi=False,fW=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jV:
  width=mR(v+1)
 else:
  width=mR(v)
 if jm=="first":
  lu=[]
  for x in seq:
   if x not in lu:
    lu.append(x)
 else:
  lu=list(distinct)
 pZ={x:i for i,x in enumerate(lu)};counts={};rows=[];mN=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jG=x in counts;he=counts.get(x,0)
  if gi:
   counts[x]=he+1
  r3=(l6 or fW is not None or len(counts)<v)
  _root,paths,rt=oZ(counts,distinct,lV,r3,
   fW)
  if jG:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fW is not None or jG or gi:
   code=paths[x]
   if jG:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qx=paths[oQ];fixed=format(pZ[x],"b").zfill(width)if width else""
   code=qx+fixed;split[0]+=len(qx);split[1]+=width
  if not jG:
   first_bits[x]=len(code)
  cum+=len(code);mN.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jG,he,code,len(code),cum))
  if not gi:
   counts[x]=he+1
 bitstring="".join(mN)
 fV=(l6 or fW is not None or len(counts)<v)
 _root,final_paths,final_depths=oZ(counts,distinct,lV,
  fV,fW)
 if gi:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=j6(seq,bitstring,distinct,width,
   lu,lV,l6,fW)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fC(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mR(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;r0=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,oQ,v,nyt))
  r0(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pw=c1 or c2
   if pw:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pw))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def ki(seq,i,window,max_len,overlap,jS):
 n=len(seq);pp,best_d=0,0;sh=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sh if overlap else min(sh,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pp or(jS and ell==pp and ell>0):
   pp,best_d=ell,d
   if pp==sh and not jS:
    break
 return pp,best_d
def nR(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jS=False,hz=True,lQ=True,fZ=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mR(v)if v>1 else 0;lB=(1 if hz else 0)+width
 m5=mR(window)if window>1 else 0
 p5=mR(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,rr=ki(seq,i+1,window,max_len,overlap,jS
    )
   if pL>=ell+1:
    hm=True
  if hm:
   charge=lB;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lQ else 0)+m5+p5);cum+=charge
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
def gA(seq,order):
 freq=je(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gG(freq)
def lJ(codes,initial,offset=0,cap=None,pu=None,lR=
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
  out.extend(cur);skip=(lR is not None and len(prev)>=lR)
  if not skip:
   if cap is not None and pu=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pu=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qk(seq,order="sorted",offset=0,cap=None,pu=None,
 lR=None,mr="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gA(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lR is not None and len(w)>=lR:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pu=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pu=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,ru,sm in raw:
  if mr=="fixed_final":
   width=mR(max(2,final_size))
  elif mr=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mR(vv))
  elif mr=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mR(sm+1))
  else:
   width=max(1,mR(sm))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sm),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sm))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lJ([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pu=pu,lR=lR)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bJ(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);mn=limit if feasible else mR(m)
 order={x:i for i,x in enumerate(alphabet)}
 sT=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sT)
 for _level in range(mn,1,-1):
  qD=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qD.append((a[0]+b[0],1,len(qD),(a,b)))
  queue=sorted(sT+qD,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def j9(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hj(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jS=False,header_mode="primary",i1=4,qm=15,
 pR=False,k9=False,pv=False,hB=False,
 cB=None):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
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
 if pv:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bJ(freq,alphabet,qm)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=j9(lengths,alphabet)
  qb={x:codes[x]for x in ll_alphabet if x in codes}
  kR={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pR:
   w_ll=mR(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bJ(ll_freq,ll_alphabet,qm)
  if k9:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bJ(dist_freq,dist_alphabet,qm)
  qb=j9(ll_lengths,ll_alphabet)
  kR=j9(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pv:
  header=3+i1*len(alphabet)
 else:
  lC=(len(ll_alphabet)if cB is None else
   cB)
  header=(3+i1*lC+i1*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kx=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kx.append(qb[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kx.append(qb[("len",ell)])
   kx.append(kR[arg])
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
 kx.append(qb[("eob",)]);bits="".join(kx)
 rev_ll={c:x for x,c in qb.items()}
 qS={c:x for x,c in kR.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qS),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qS:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qS[hit_d]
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
def dt(seq,pos,fO,mode):
 if mode=="single":
  return 0
 if fO:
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
  if fO:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bV(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def iR(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jS=False,hd="primary",oh=4,i1=4
 ,header_mode="primary",qm=15,hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hc=[];su=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   su.append((start,arg))
  else:
   op=su[0][0]if su else start
   hc.append((op,list(su),ell,arg));su=[]
 if su:
  hc.append((su[0][0],list(su),0,0))
 n_ctx=bV(hd);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fO=True
 for _start,lits,_ell,_d in hc:
  for pos1,sym in lits:
   ctx=dt(seq,pos1-1,fO,hd);fO=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bJ(lit_freq[c],distinct,64 if qm is
  None else qm)for c in range(n_ctx)]
 nF=[j9(lit_lengths[c],distinct)for c in range(n_ctx)]
 mW=sorted({(len(lits),ell)for _s,lits,ell,_d in hc})
 cmd_alphabet=mW+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hc:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bJ(cmd_freq,cmd_alphabet,64 if qm is
  None else qm)
 mV=j9(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(oh)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*oh;explicit=0;g9=[]
 for _s,_lits,ell,d in hc:
  if not ell:
   g9.append(None)
   continue
  if oh and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;g9.append(sym)
  if oh:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oh]
 dist_lengths=bJ(dist_freq,dist_alphabet,64 if qm
  is None else qm)
 kR=j9(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+i1*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kx=[]
 for idx,(start,lits,ell,d)in enumerate(hc,1):
  pair=(len(lits),ell);rD=cmd_lengths[pair];kx.append(mV[pair])
  p9=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   p9.append(ln);kx.append(nF[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pH=0
  if ell:
   sym_d=g9[idx-1];pH=dist_lengths[sym_d]
   kx.append(kR[sym_d]);kL=start+len(lits)
   for j in range(ell):
    allocated[kL-1+j]+=(rD+pH)/ell
    covered_counts[seq[kL-1+j]]+=1
  charge=rD+sum(p9)+pH;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rD,
   pH,tuple(p9),sum(p9),charge,payload))
  hf=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);hf+=seq[cs-1:cs-1+ell]
  for x in set(hf):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kx.append(mV[("eob",)]);bits="".join(kx)
 sH={c:x for x,c in mV.items()}
 sI=[{c:x for x,c in codes.items()}for codes in nF]
 qS={c:x for x,c in kR.items()}
 sg=max((len(c)for c in sH),default=0)
 si=[max((len(c)for c in rev),default=0)for rev in sI]
 qn=max((len(c)for c in qS),default=0)
 def qN(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pF=[];cv=True
 while True:
  sym,pos2=qN(sH,pos,sg)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hd=="single":
    ctx=0
   elif cv:
    base=0;ctx=(2*base+(len(decoded)%2)if hd=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hd=="primary":
     ctx=base
    elif hd=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cv=False;lit,pos2=qN(sI[ctx],pos,si[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qN(qS,pos,qn)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pF):
     ok=False
     break
    d=pF[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if oh:
    pF=[d]+[x for x in pF if x!=d];pF=pF[:oh]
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
def kb(s7,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 sW=sum(s7.get(x,0)for x in alphabet)
 if rest<=0 or sW<=0:
  return q
 raw={x:rest*s7.get(x,0)/sW for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-s7.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oP(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jS=False,oh=3,fse_l=4096,hA="fse",
 i1=4,header_mode="primary",qm=15,hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 q0=[];su=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   su.append((start,arg))
  else:
   os=su[0][0]if su else start
   q0.append((os,list(su),ell,arg));su=[]
 if su:
  q0.append((su[0][0],list(su),0,0))
 fX=[];jp=[]
 for _s,lits,_ell,_d in q0:
  for pos1,sym in lits:
   fX.append(pos1);jp.append(sym)
 lit_n=len(jp);lit_freq=Counter(jp);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kb(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,64 if qm is
   None else qm)
  for pos1,sym in zip(fX,jp):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jf=list(jp);fse_ok=True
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
   x=jp[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fX[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jf=[]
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
   jf.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jf==jp and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in q0})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in q0);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in q0 if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in q0 if ell);ring=[]
 ring_hits=[0]*oh;explicit=0;repeat_n=0;l9=[]
 for _s,_lits,ell,d in q0:
  if not ell:
   l9.append(None)
   continue
  if oh and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  l9.append(sym)
  if oh:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oh]
 lY={s for s in l9 if s}
 of_alphabet=([("R",k+1)for k in range(oh)if("R",k+1)in lY
  ]+sorted((s for s in lY if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in l9 if s)
 limit=64 if qm is None else qm
 ll_lengths=bJ(ll_freq,ll_alphabet,limit)
 ml_lengths=bJ(ml_freq,ml_alphabet,limit)
 of_lengths=bJ(of_freq,of_alphabet,limit)
 qb=j9(ll_lengths,ll_alphabet)
 qp=j9(ml_lengths,ml_alphabet)
 qA=j9(of_lengths,of_alphabet)
 cy=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+i1*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cy)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qY=0;kO=0;kx=[];i7=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(q0,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=l9[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+i7
  if ell:
   kL=start+ll
   for j in range(ell):
    allocated[kL-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kL-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;kO+=charge
  qY+=ll_len+ml_len+of_len;kx.append(qb[ll])
  if ell:
   kx.append(qp[ell]);kx.append(qA[of_sym])
  kJ=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kJ,lit_nb,ll_len,ml_len,
   of_len,charge,kO))
  hf=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hf+=seq[cs-1:cs-1+ell]
  for x in set(hf):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qY+=eob_len;kx.append(qb[("eob",)])
 bits="".join(kx);payload=lit_bits+qY
 rev_ll={c:x for x,c in qb.items()};rev_ml={c:x for x,c in qp.items()}
 rev_of={c:x for x,c in qA.items()}
 def qN(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nH=list(jf);pos=0;ok=fse_ok;pF=[]
 while ok:
  sym,pos2=qN(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nH):
   ok=False
   break
  decoded.extend(nH[:ll]);nH=nH[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qN(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qN(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pF):
    ok=False
    break
   d=pF[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if oh:
   pF=[d]+[x for x in pF if x!=d];pF=pF[:oh]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nH and pos==qY==len(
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
def qe(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jS=False,hK=16,hA="fixed",mg=
 8,header_mode="primary",hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 width_v=max(1,mR(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 q0=[];su=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   su.append((start,arg))
  else:
   os=su[0][0]if su else start
   q0.append((os,list(su),ell,arg));su=[]
 if su:
  q0.append((su[0][0],list(su),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in q0 for _p,sym in lits)
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nk(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kO=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(q0,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*nk(ll);ml_ext=8*nk(ell-4)if ell else 0
  qB=hK if ell else 0
  charge=(mg+ll_ext+ml_ext+qB+lit_bits);kO+=charge
  split["token"]+=mg;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qB;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kL=start+ll;per=(mg+ll_ext+ml_ext+qB)/ell
   for j in range(ell):
    allocated[kL-1+j]+=per;covered_counts[seq[kL-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mg,lit_bits,ll_ext,ml_ext,
   qB,charge,kO))
  hf=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hf+=seq[cs-1:cs-1+ell]
  for x in set(hf):
   covering_counts[x]+=1
 payload=kO;decoded=[]
 nH=[sym for _s,lits,_e,_d in q0 for _p,sym in lits];ok=True
 for _start,lits,ell,d in q0:
  ll=len(lits)
  if ll>len(nH):
   ok=False
   break
  decoded.extend(nH[:ll]);nH=nH[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nH)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jQ(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jS=False,mY="cheapest",hA="fixed",
 f3="primary",q7="primary",hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 width_v=max(1,mR(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nd=[];su=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   su.append((start,arg))
  else:
   if su:
    nd.append((su[0][0],list(su),0,0));su=[]
   nd.append((start,[],ell,arg))
 if su:
  nd.append((su[0][0],list(su),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nd for _p,sym in lits)
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def ov(ll):
  if q7=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def iW(ell,d):
  if mY=="copy2":
   return 24,"copy_2"
  if mY=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if f3!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kO=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(nd,1):
  if lits:
   ll=len(lits);tag=8*ov(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kO+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kO))
   hf=[sym for _p,sym in lits]
  else:
   charge,label=iW(ell,d);kO+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kO))
   hf=seq[start-1:start-1+ell]
  for x in set(hf):
   covering_counts[x]+=1
 payload=kO;decoded=[]
 nH=[sym for _s,lits,_e,_d in nd for _p,sym in lits];ok=True
 for _start,lits,ell,d in nd:
  ll=len(lits)
  if ll>len(nH):
   ok=False
   break
  decoded.extend(nH[:ll]);nH=nH[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nH)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qj(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jS=False,mY="cheapest",hA="fixed",
 header_mode="primary",q7="primary",hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 width_v=max(1,mR(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nd=[];su=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   su.append((start,arg))
  else:
   if su:
    nd.append((su[0][0],list(su),0,0));su=[]
   nd.append((start,[],ell,arg))
 if su:
  nd.append((su[0][0],list(su),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nd for _p,sym in lits)
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def ov(ll):
  if q7=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def iW(ell,d):
  if mY=="medium":
   return 24,"medium_copy"
  if mY=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lj=0
 if header_mode!="excluded":
  lj=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kO=0
 split={"header":lj//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lj//2}
 for idx,(start,lits,ell,d)in enumerate(nd,1):
  if lits:
   ll=len(lits);tag=8*ov(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kO+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kO))
   hf=[sym for _p,sym in lits]
  else:
   charge,label=iW(ell,d);kO+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kO))
   hf=seq[start-1:start-1+ell]
  for x in set(hf):
   covering_counts[x]+=1
 payload=kO;decoded=[]
 nH=[sym for _s,lits,_e,_d in nd for _p,sym in lits];ok=True
 for _start,lits,ell,d in nd:
  ll=len(lits)
  if ll>len(nH):
   ok=False
   break
  decoded.extend(nH[:ll]);nH=nH[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lj+payload;ok=bool(ok and decoded==seq and not nH)
 return{"total":total,"header":lj,"preamble":lj,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nO(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jS=False,qO=4,hA="fixed",header_mode=
 "primary",hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 width_v=max(1,mR(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;li=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kO=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];og= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;hf=[arg]
  else:
   d=arg;p6=mR(ell)
   if qO>0 and d in ring:
    og=ring.index(d);charge=4+p6;split["rep_match"]+=charge
   else:
    og= -1;charge=20+p6;split["explicit_match"]+=charge
   if qO>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qO:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   hf=seq[start-1:start-1+ell]
  kO+=charge
  elements.append((idx,kind,start,ell,d,og,charge,kO))
  for x in set(hf):
   covering_counts[x]+=1
 payload=kO;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=li+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":li,"preamble":li,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qh(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jS=False,sJ=32,hA="fixed",header_mode=
 "primary",oy=8,hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 width_v=max(1,mR(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hB:
   raw.append(("literal",i));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sJ):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kO=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hP=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hP;split["control"]+=8;split["literal_payload"]+=hP
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   hf=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,kO+charge))
  else:
   _k,start,d,ell=item
   if ell<=oy:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hf=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,kO+charge))
  kO+=charge
  for x in set(hf):
   covering_counts[x]+=1
 payload=kO;decoded=[];ok=True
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
def nN(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jS=False,block=8,hA="fixed",header_mode=
 "primary",match_charge=16,hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 width_v=max(1,mR(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hB:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;r4=len(raw)
 blocks=(r4+block-1)//block if r4 else 0;full_blocks=r4//block
 partial_items=r4%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kO=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iP=block if idx<=full_blocks*block else partial_items
  lP=8.0/iP if iP else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lP
   allocated[start]+=charge;hf=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lP;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hf=seq[start:start+ell]
  kO+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kO if kO!=int(kO)else int(
   kO)))
  for x in set(hf):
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
def nQ(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jS=False,block=8,hA="fixed",header_mode=
 "primary",match_charge=16,hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 width_v=max(1,mR(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hB:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ki(seq,i,window,max_len,overlap,jS)
  hm=ell<min_match
  if lazy and not hm and i+1<n:
   pL,_dn=ki(seq,i+1,window,max_len,overlap,jS)
   if pL>=ell+1:
    hm=True
  if hm:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;r4=len(raw)
 blocks=(r4+block-1)//block if r4 else 0;full_blocks=r4//block
 partial_items=r4%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kO=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iP=block if idx<=full_blocks*block else partial_items
  lP=8.0/iP if iP else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lP
   allocated[start]+=charge;hf=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lP;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hf=seq[start:start+ell]
  kO+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kO if kO!=int(kO)else int(
   kO)))
  for x in set(hf):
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
def gz(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def lG(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jS=False,block=8,hA="fixed",header_mode=
 "primary",match_charge=16,hB=False,cz=None):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 width_v=max(1,mR(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hB:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cz if cz else gz(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=ki(chunk,i,eff_w,cap,overlap,jS);hm=ell<min_match
   if lazy and not hm and i+1<len(chunk):
    lb2=cz if cz else gz(i+1)
    pL,_dn=ki(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jS)
    if pL>=ell+1:
     hm=True
   if hm:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hA=="huffman":
  lit_lengths=bJ(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 d9=[0]*len(chunks)
 for item in raw:
  d9[item[0]]+=1
 blocks=sum((c+block-1)//block for c in d9)
 full_blocks=sum(c//block for c in d9)
 partial_blocks=sum(1 for c in d9 if c%block)
 partial_items=d9[-1]%block if d9 else 0;py=Counter()
 iQ=[];lv=[]
 for item in raw:
  ci=item[0];hQ=py[ci];py[ci]+=1;bi=hQ//block
  lv.append((ci,bi))
 iO=Counter(lv);block_starts=[];jH=set()
 for item,key in zip(raw,lv):
  if key not in jH:
   jH.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kO=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 e3=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lP=8.0/iO[lv[idx-1]]
  hu=(16.0/d9[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lP+hu;allocated[start]+=charge
   hf=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lP+hu
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hf=seq[start:start+ell]
  e3[ci]+=base;kO+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),kO if kO!=int(kO)else
   int(kO)))
  for x in set(hf):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  ry=(d9[ci]+block-1)//block
  e3[ci]+=8*ry+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),d9[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),e3[ci])for ci in range(len(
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
def mE(of,ring,jD):
 if jD and of in ring:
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
 if jD:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def ql(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jS=False,jD=True,hA=
 "huffman",header_mode="primary",k1=0,hB=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 pZ={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mR(v))if v>1 else 1
 kz=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kz):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hB:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pZ[block[i]],None
     ))
    i+=1
    continue
   ell,d=ki(block,i,window,max_len,overlap,jS)
   hm=ell<min_match
   if lazy and not hm and i+1<len(block):
    pL,_dn=ki(block,i+1,window,max_len,overlap,jS)
    if pL>=ell+1:
     hm=True
   if hm:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pZ[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mE(d,ring,jD);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 d8=[0]*len(kz)
 for item in raw:
  d8[item[0]]+=1
 hF=[];eZ=[];block_headers=[]
 for bi in range(len(kz)):
  items=[r for r in raw if r[0]==bi];nU=Counter(r[9]for r in items)
  p7=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hv(nU);ll,_,_=hv(p7)
  hF.append(ml);eZ.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nU)+4*len(p7))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kO=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 e2=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hA=="fixed":
   nT=width_v
  else:
   nT=hF[bi][sym]
  jn=eZ[bi][ls]if ls is not None else 0
  k0=extra+(k1 if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nT;split["length_tree"]+=jn
  split["extra_offset"]+=k0;iK=nT+jn+k0
  element_bases.append(iK)
  hu=(block_headers[bi]/d8[bi]if d8[
   bi]else 0.0)
  charge=iK+hu
  if kind=="literal":
   allocated[start]+=charge;hf=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hf=seq[start:start+ell]
  e2[bi]+=iK;kO+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),kO if kO!=int(
   kO)else int(kO)))
  for x in set(hf):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kz):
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
     if jD:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jD:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),d8[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),e2[bi])for bi in range(len(
  kz)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kz),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hF),"length_distinct":sum(
  len(x)for x in eZ),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bW(sK):
 bits=bin(sK+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kA(seq,block_size=4096,sX=True,sY=True,sZ=True
 ,e5=False,group_size=50,header_mode="primary",ja=
 False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq))
 kz=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sk=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];ht=0;kO=0.0;decoded=[];ok=True
 for bi,block in enumerate(kz):
  base=bi*block_size;eQ=gG(set(block));sent=jK(block)
  if e5:
   alphabet=[sent]+eQ
  else:
   alphabet=eQ+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sX:
   ext=block+[sent];order=b6([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   iX=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   iX=[base+j for j in range(len(block))]
  if sY:
   mtf=lT(last,alphabet)
  else:
   mtf=[]
  sk.extend(mtf)
  dQ=([ln for val,ln in sL(mtf)if val==0]if sY
   else[])
  zero_runs.extend(dQ);coded=[]
  if sY:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sZ:
     sK=1
     while j+sK<len(mtf)and mtf[j+sK]==0:
      sK+=1
     cover=tuple(range(j,j+sK))
     for sym in bW(sK):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sK
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;iU=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;iU=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if ja:
   width=max(1,mR(iU))if iU>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    iU)}
   me=0
  else:
   lengths=bJ(freq,list(range(iU)),20);me=5
   qJ=lengths[0]
   for sym in range(iU):
    me+=1+2*abs(lengths[sym]-qJ);qJ=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(iU))
  groups= -(-len(coded)//group_size);ht+=groups;f8=3+15+groups
  ji=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  kK=sum(lengths[sym]for sym,_k,_c in coded)
  qC=(ji+f8+me);block_headers.append(ji)
  block_overheads.append(qC);split["block_header"]+=ji
  split["selector"]+=f8;split["table_header"]+=me
  split["coded"]+=kK
  per_block.append((bi,len(block),a_size,primary_index,len(
   dQ),len(coded),groups,qC+kK))
  spread=(qC+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qC/len(coded);kO+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),kO if kO!=int(kO)else
    int(kO)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oj=set()
   for j in cover:
    pos=iX[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oj.add(seq[pos])
   for x in oj:
    covering_counts[x]+=1
  if sY:
   for j,v in enumerate(mtf):
    if v==0 and iX[j]is not None:
     covered_counts[seq[iX[j]]]+=1
  sT=[sym for sym,_k,_c in coded]
  if ja:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sT)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=j9(lengths,list(range(iU)))
   bitstr="".join(codes[sym]for sym in sT)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sT or consumed!=kK:
   ok=False
  if sY:
   sl=[];su=[]
   for sym in got:
    if sym==eob:
     break
    if sZ and sym in(0,1):
     su.append(sym)
     continue
    if su:
     sK=sum((d+1)*(1<<k)for k,d in enumerate(su))
     sl.extend([0]*sK);su=[]
    sl.append(0 if sym==0 else sym-1)
   if su:
    sK=sum((d+1)*(1<<k)for k,d in enumerate(su))
    sl.extend([0]*sK)
   lst=list(alphabet);p4=[]
   for idx in sl:
    x=lst[idx];p4.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   p4=[alphabet[sym]for sym in got if sym!=eob]
  if sX:
   starts={}
   for pos,x in enumerate(sorted(p4,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in p4:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   mX=[];idx=primary_index
   for _ in range(len(p4)):
    mX.append(p4[idx]);idx=lf[idx]
   sE=mX[::-1];mO=sE[:-1]
   if sE!=ext:
    ok=False
  else:
   mO=p4
  if mO!=block:
   ok=False
  decoded.extend(mO)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kz),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sk,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":ht,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dO(value):
 return 8*(-(-max(1,value.bit_length())//7))
def s8(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jS=False,qO=4,c9=
 False,cK=True,kF="choice",container_mode=
 "primary",fY=2):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 wlit=max(1,mR(v))if v else 0
 kH=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;kO=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kH):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=ki(chunk,i,window,max_len,overlap,jS)
   hm=ell<min_match
   if lazy and not hm and i+1<m:
    pL,_dn=ki(chunk,i+1,window,max_len,overlap,jS)
    if pL>=ell+1:
     hm=True
   if hm:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mg=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=fY+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    p6=mR(ell)
    if qO>0 and arg in ring:
     slot=ring.index(arg);charge=4+p6;tkind="rep_match"
    else:
     slot= -1;charge=20+p6;tkind="explicit_match"
    if qO>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qO:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mg+=charge
  props=8 if(cK or ci==0)else 0;jr=40+props
  hE=mg+32;gg=24;fc=m*wlit
  if kF=="uncompressed":
   choice="uncompressed"
  elif kF=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jr+hE<=gg+
    fc else"uncompressed")
  if c9 or ci==0:
   reset="dict+state+props"
  elif cK:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   ji=jr;hP=hE
  else:
   ji=gg;hP=fc;reset="uncompressed"
  chunk_headers+=ji;chunk_payloads+=hP
  sN=(gg+fc-ji-hP)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   ji,hP,sN))
  counts[choice+"_chunk"]+=1;spread=ji/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kT=32/m
   for t in range(m):
    allocated[base+t]+=kT
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;kO+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kO))
    element_bases.append(charge);hf=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(hf):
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
   kO+=hP
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hP,kO))
   element_bases.append(hP)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kD=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kD)//8
  )
 varints=(dO(1),dO(unpadded),dO(n)
  )
 nz=8+sum(varints);lt=nz+(-nz)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kD,"index":lt,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kH),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
ek=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dp=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
do=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cM=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cT(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(ek)-1):
  if ek[idx]<=ml<ek[idx+1]:
   return(257+idx,ek[idx],dp[idx])
 return 285,258,0
def cd(of):
 of=min(max(of,1),32768)
 for idx in range(len(do)-1):
  if do[idx]<=of<do[idx+1]:
   return(idx,do[idx],cM[idx])
 return(29,do[29],cM[29])
def mC(lengths):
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
def nr(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jS=False,ky="dynamic",container_mode="primary",
 ju=None,cA=0):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 wlit=max(1,mR(v))if v else 0
 if ju:
  chunks=[seq[i:i+ju]for i in range(0,n,ju)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kO=0;decoded=[];ok=True;pQ=tuple(0 for _ in range(286))
 k6=tuple(0 for _ in range(30));pP=tuple(0 for _ in range(19))
 nm=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*ju if ju else 0);m=len(chunk)
  eS=gG(set(chunk))
  sym_of={x:i for i,x in enumerate(eS)};raw=[]
  if ky=="stored":
   raw=[]
  elif ky=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ki(chunk,i,window,max_len,overlap,jS);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pL,_dn=ki(chunk,i+1,window,max_len,overlap,jS
      )
     if pL>=ell+1:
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
    ll_freq[cT(ell)[0]]+=1;dist_freq[cd(arg)[0]]+=1
  if ky!="stored":
   ll_freq[256]+=1
  if ky in("dynamic","static"):
   hC=bJ(ll_freq,list(range(286)),15)
   eU=bJ(dist_freq,list(range(30)),15)
  elif ky=="fixed":
   hC={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eU={x:5 for x in range(30)}
  else:
   hC={x:0 for x in range(286)};eU={x:0 for x in range(30)}
  r9=[hC[x]for x in range(286)]
  m6=[eU[x]for x in range(30)]
  if ky in("dynamic","static"):
   rle=mC(r9+m6);rC=Counter(sym for sym,_t,_e in rle)
   g8=bJ(rC,list(range(19)),7)
   table=sum(g8[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ky=="fixed":
   rle=[];g8={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g8={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pQ=tuple(r9);k6=tuple(m6)
   pP=tuple(g8[x]for x in range(19));nm=list(rle)
  mg=0;lS=0;hG=0
  if ky=="stored":
   mg=m*wlit;kO+=mg
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mg,
    kO))
   element_bases.append(mg)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hC[sym_of[arg]];lS+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cT(ell);dsym,_db,dextra=cd(arg)
     charge=(hC[lsym]+lextra+eU[dsym]+dextra);hG+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hf=chunk[start:start+ell]
     for x in set(hf):
      covering_counts[x]+=1
     for x in hf:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mg+=charge;kO+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kO))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pN=(0 if ky=="stored"else hC[256])
  if ky!="stored":
   kO+=pN
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pN,
    kO))
   element_bases.append(pN);counts["eob"]+=1
  if ky=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mg+pN))%8
  gzip_header=80+cA;trailer=64;gc=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gc=0
  hH=(gzip_header+block_header+gc+mg+
   pN+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gc;split["tokens"]+=mg;split["eob"]+=pN
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lS+hG,lS,hG
   ,gzip_header,block_header,gc,mg,pN,padding,
   trailer,hH))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pQ
  ,"dist_lengths":k6,"cl_lengths":pP,"rle":nm,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oN(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jS=False,ky="dynamic",container_mode="primary",
 ju=None,cA=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 wlit=max(1,mR(v))if v else 0
 if ju:
  chunks=[seq[i:i+ju]for i in range(0,n,ju)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kO=0;decoded=[];ok=True;pQ=tuple(0 for _ in range(286))
 k6=tuple(0 for _ in range(30));pP=tuple(0 for _ in range(19))
 nm=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*ju if ju else 0);m=len(chunk)
  eS=gG(set(chunk))
  sym_of={x:i for i,x in enumerate(eS)};raw=[]
  if ky=="stored":
   raw=[]
  elif ky=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ki(chunk,i,window,max_len,overlap,jS);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pL,_dn=ki(chunk,i+1,window,max_len,overlap,jS
      )
     if pL>=ell+1:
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
    ll_freq[cT(ell)[0]]+=1;dist_freq[cd(arg)[0]]+=1
  if ky!="stored":
   ll_freq[256]+=1
  if ky in("dynamic","static"):
   hC=bJ(ll_freq,list(range(286)),15)
   eU=bJ(dist_freq,list(range(30)),15)
  elif ky=="fixed":
   hC={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eU={x:5 for x in range(30)}
  else:
   hC={x:0 for x in range(286)};eU={x:0 for x in range(30)}
  r9=[hC[x]for x in range(286)]
  m6=[eU[x]for x in range(30)]
  if ky in("dynamic","static"):
   rle=mC(r9+m6);rC=Counter(sym for sym,_t,_e in rle)
   g8=bJ(rC,list(range(19)),7)
   table=sum(g8[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ky=="fixed":
   rle=[];g8={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g8={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pQ=tuple(r9);k6=tuple(m6)
   pP=tuple(g8[x]for x in range(19));nm=list(rle)
  mg=0;lS=0;hG=0
  if ky=="stored":
   mg=m*wlit;kO+=mg
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mg,
    kO))
   element_bases.append(mg)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hC[sym_of[arg]];lS+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cT(ell);dsym,_db,dextra=cd(arg)
     charge=(hC[lsym]+lextra+eU[dsym]+dextra);hG+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hf=chunk[start:start+ell]
     for x in set(hf):
      covering_counts[x]+=1
     for x in hf:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mg+=charge;kO+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kO))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pN=(0 if ky=="stored"else hC[256])
  if ky!="stored":
   kO+=pN
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pN,
    kO))
   element_bases.append(pN);counts["eob"]+=1
  if ky=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mg+pN))%8
  zlib_header=16+cA;trailer=32;gc=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gc=0
  hH=(zlib_header+block_header+gc+mg+
   pN+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gc;split["tokens"]+=mg;split["eob"]+=pN
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lS+hG,lS,hG
   ,zlib_header,block_header,gc,mg,pN,padding,
   trailer,hH))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pQ
  ,"dist_lengths":k6,"cl_lengths":pP,"rle":nm,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rm(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jS=False,ky="dynamic",container_mode="primary",
 ju=None,cA=0):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 wlit=max(1,mR(v))if v else 0
 if ju:
  chunks=[seq[i:i+ju]for i in range(0,n,ju)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 kO=0;decoded=[];ok=True;pQ=tuple(0 for _ in range(286))
 k6=tuple(0 for _ in range(30));pP=tuple(0 for _ in range(19))
 nm=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*ju if ju else 0);m=len(chunk)
  eS=gG(set(chunk))
  sym_of={x:i for i,x in enumerate(eS)};raw=[]
  if ky=="stored":
   raw=[]
  elif ky=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ki(chunk,i,window,max_len,overlap,jS);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pL,_dn=ki(chunk,i+1,window,max_len,overlap,jS
      )
     if pL>=ell+1:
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
    ll_freq[cT(ell)[0]]+=1;dist_freq[cd(arg)[0]]+=1
  if ky!="stored":
   ll_freq[256]+=1
  if ky in("dynamic","static"):
   hC=bJ(ll_freq,list(range(286)),15)
   eU=bJ(dist_freq,list(range(30)),15)
  elif ky=="fixed":
   hC={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eU={x:5 for x in range(30)}
  else:
   hC={x:0 for x in range(286)};eU={x:0 for x in range(30)}
  r9=[hC[x]for x in range(286)]
  m6=[eU[x]for x in range(30)]
  if ky in("dynamic","static"):
   rle=mC(r9+m6);rC=Counter(sym for sym,_t,_e in rle)
   g8=bJ(rC,list(range(19)),7)
   table=sum(g8[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ky=="fixed":
   rle=[];g8={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g8={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pQ=tuple(r9);k6=tuple(m6)
   pP=tuple(g8[x]for x in range(19));nm=list(rle)
  mg=0;lS=0;hG=0
  if ky=="stored":
   mg=m*wlit;kO+=mg
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mg,
    kO))
   element_bases.append(mg)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hC[sym_of[arg]];lS+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cT(ell);dsym,_db,dextra=cd(arg)
     charge=(hC[lsym]+lextra+eU[dsym]+dextra);hG+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hf=chunk[start:start+ell]
     for x in set(hf):
      covering_counts[x]+=1
     for x in hf:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mg+=charge;kO+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kO))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pN=(0 if ky=="stored"else hC[256])
  if ky!="stored":
   kO+=pN
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pN,
    kO))
   element_bases.append(pN);counts["eob"]+=1
  if ky=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mg+pN))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cA if mi==0 else 0;gc=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gc=0
  hH=(local_header+central_directory+eocd+extra+block_header+
   gc+mg+pN+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gc;split["tokens"]+=mg;split["eob"]+=pN
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lS+hG,lS,hG
   ,local_header,block_header,gc,mg,pN,padding,
   central_directory,eocd,extra,hH))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pQ
  ,"dist_lengths":k6,"cl_lengths":pP,"rle":nm,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if ky=="stored"else 8)}
ih=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def iv(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(ih,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fz(header):
 return sum(header)
def q8(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kX=None):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if kX:
  chunks=[seq[i:i+kX]for i in range(0,n,kX)]or[[]]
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
 fL=0;i4=0
 if fmt in("pax","longname"):
  fL=1;i4=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 dT=0;fE=0;eR=0;ji=0;dU=0
 kO=0;decoded=[];ok=True;hp=None;k7=0;qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   q5=m*wlit;data_bytes=dict_bytes+(q5+7)//8;data_bits=q5
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  g5=((data_bytes+511)//512)*512 if data_bytes else 0
  mP=g5-data_bytes
  hdr=iv(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hp=hdr;k7=data_bytes
  ji+=4096;dU+=8*g5;dT+=data_bits
  fE+=byte_pad;eR+=mP;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=g5//512
  n6.append((ei,m,fmt,data_mode,m,4096,8*g5,8*mP+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   kO+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 pM=8*512*end_blocks
 subtotal_bytes=512*fL+(512 if fL else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in n6)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jA=8*record_bytes;k0=8*i4;ni=len(chunks)
 split={"header_name":800*ni,"header_rest":3296*ni,
  "extra_entry":k0,"data_bits":dT,"dictionary":8*
  dict_bytes*ni if data_mode=="dictionary"else 0,"byte_padding":
  fE,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in n6)),"end_blocks":pM,"record_padding":
  jA}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dT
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
 checksum=fz(hp)if hp else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":ni,
  "chunk_size":kX or 0,"window":blocking,"per_chunk":tuple(
  n6),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dU,"packed_bytes":
  dU//8,"metadata":{"bytes":total_bytes,"pack":ni,
  "unpack":end_blocks,"files":ni+fL,"name_bytes":len(
  name)},"lit_bits":dT,"rep_bits":fE,"exp_bits":
  split["block_padding"],"uncomp_bits":jA,"files":ni+
  fL,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":k7,
  "data_blocks_bytes":((k7+511)//512)*512 if k7 else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gn=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gr(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mA(fmt,lk,qt):
 total=lk+qt+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eC(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def m0(seq,fmt="newc",trailer=True,archive_block=512,nZ=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kX=None):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if kX:
  chunks=[seq[i:i+kX]for i in range(0,n,kX)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  name=b"x"
 elif nZ=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 dT=0;fE=0;kO=0;decoded=[];ok=True;qH=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 k8=();k7=0;i8=0;eW=0;subtotal_bytes=0
 def i4(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def mH(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=i4(kind)
  hdr,_vals=gr(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mA(fmt,len(hdr),len(ename));dpad=eC(fmt,len(edata))
  sV=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sV
  subtotal_bytes+=sV;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  mH(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  hdr,vals=gr(name,data_bytes,fmt=fmt,check=check)
  npad=mA(fmt,len(hdr),len(name));dpad=eC(fmt,data_bytes)
  if ei==0:
   k8=vals;k7=data_bytes;i8=check;eW=dpad
  se=6 if fmt!="binary"else 2;split["header_magic"]+=8*se
  split["header_fields"]+=8*(len(hdr)-se);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  i0=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=i0
  dT+=data_bits;fE+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n6.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 if extra_entry=="hardlink":
  mH("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gr(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mA(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  iy=(-subtotal_bytes)%archive_block
 else:
  iy=0
 split["archive_padding"]=8*iy;total=sum(split.values())
 hP=dT
 if container_mode=="data_only":
  total=hP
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
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ni=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ni,"chunk_size":kX or 0,"window":archive_block,
  "per_chunk":tuple(n6),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(k7+eW),
  "packed_bytes":k7+eW,"metadata":{"bytes":
  total_bytes,"pack":ni,"unpack":1 if trailer else 0,"files":
  ni+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dT,"rep_bits":fE,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  ni+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":i8,"check_hex":"%08x"%i8,
  "data_bytes":k7,"data_padded_bytes":k7+eW,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":iy,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":k8,
  "header_hex":tuple("%08x"%x for x in k8),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":n6[0][5]//8 if n6 else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jX=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mw=b"!<arch>\n";ef=b"!<thin>\n"
def j7(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gp(data_bytes):
 return data_bytes%2
def rw(seq,fmt="primary",nZ="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kX=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if kX:
  chunks=[seq[i:i+kX]for i in range(0,n,kX)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="x/"
 elif nZ=="no_slash":
  member_name="identifiers"
 elif nZ=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 dT=0;fE=0;kO=0;decoded=[];ok=True;qH=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 k8=();fP=();k7=0;eW=0;k2=()
 fM=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mI(jR):
  nonlocal k2,fM
  hdr,vals,renders=j7("//",len(jR),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gp(len(jR));sV=60+len(jR)+dpad
  split["extra_member"]+=8*sV;counts["extra_member"]+=1;k2=vals
  fM=renders
 if fmt=="gnu"or nZ=="long":
  mI((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=j7("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;k2=vals
  fM=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
   name_field="#1/11";mb=data_bytes+11;split["extra_member"]+=88
   dpad=gp(mb)
  elif fmt=="gnu"or nZ=="long":
   name_field="/0";mb=data_bytes;dpad=gp(data_bytes)
  else:
   name_field=member_name;mb=data_bytes;dpad=gp(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=j7(name_field,mb,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   k8=vals;fP=renders;k7=data_bytes;eW=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dT+=data_bits
  fE+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  n6.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 total=sum(split.values());hP=0 if fmt=="thin"else dT
 if container_mode=="data_only":
  total=hP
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
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ni=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ni,"chunk_size":kX or 0,"window":68,"per_chunk":tuple(
  n6),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else k7)+
  eW),"packed_bytes":(0 if fmt=="thin"else k7)+
  eW,"metadata":{"bytes":total_bytes,"pack":ni,
  "unpack":extra_n,"files":ni+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dT,"rep_bits":fE,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":ni+
  extra_n,"extra_n":extra_n,"archive_blocks":ni+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":k7,"check_hex":str(
  k7).ljust(10),"data_bytes":k7,"data_padded_bytes":
  k7+eW,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":eW,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":k8,
  "header_hex":fP,"trailer_vals":k2,"trailer_hex":
  fM,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eo=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dq=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mG(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gF(value):
 return len(mG(value))
def kn(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def km(fields):
 size=len(fields);body=mG(size)+fields;crc=kn(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dI(solid=False):
 fields=(mG(1)+mG(0)+mG(1 if solid else 0))
 return km(fields)
def eI():
 fields=(mG(5)+mG(0)+mG(0))
 return km(fields)
def dH(name,data_bytes,rf=None):
 if rf is None:
  rf=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rf,32,0,2,len(name_b))
 fields=b"".join(mG(x)for x in vals)+name_b;block,crc,size=km(fields)
 renders=tuple(tuple(mG(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gF(size)),("type",1),(
  "header_flags",1),("data_size",gF(data_bytes)),("file_flags",
  1),("unpacked_size",gF(rf)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gF(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qL(seq,rar4=False,solid=False,extra_block=None,nZ=
 "primary",container_mode="primary",data_mode="wlit",kX=None,
 gb=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if kX or gb:
  size=kX or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="x"
 elif nZ=="long":
  member_name="a"*101
 elif nZ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 dT=0;fE=0;kO=0;decoded=[];ok=True;qH=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 i6={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*i6[extra_block];counts["extra_member"]+=1
 first={};s5=len(chunks)if gb else 1;oo=7 if rar4 else 8
 lM=13 if rar4 else 8;split["signature"]+=8*oo*s5
 split["main_header"]+=8*lM*s5;split["end_header"]+=64*s5
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  directory=nZ=="directory";stored=0 if directory else data_bytes
  rf=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dH(member_name,stored,
   rf)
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
  dT+=data_bits;fE+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n6.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 total=sum(split.values())
 hP=0 if nZ=="directory"else dT
 if container_mode=="data_only":
  total=hP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  m9=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in m9)
  for k in m9:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ni=len(chunks);total_bytes=total//8
 main_block,main_crc,lO=dI(solid)
 ng,rR,nh=eI()
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ni,"chunk_size":(kX or 4096)if(kX or
  gb)else 0,"window":51,"per_chunk":tuple(n6),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":ni,"unpack":extra_n,
  "files":ni+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dT,"rep_bits":fE,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":ni+extra_n,"extra_n"
  :extra_n,"archive_blocks":ni+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mG(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+ni+extra_n+(2*(s5-1)if gb else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,lO,rR,nh),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,nh,rR),
  "trailer_hex":tuple(tuple(mG(x))for x in(5,0,0)),"magic":
  dq if rar4 else eo,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eg=tuple(b"MSCF")
def o6(value):
 return int(value).to_bytes(2,"little")
def o7(value):
 return int(value).to_bytes(4,"little")
def pt(seq,gf=0,reserved_area=False,n8=False,
 set_id=0,ny=0,nZ="primary",container_mode="primary",
 data_mode="wlit",kX=None,jb=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX or jb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="x"
 elif nZ=="long":
  member_name="a"*101
 elif nZ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=nZ=="directory";files=len(chunks)
 folders=files if jb else 1
 i4=12 if reserved_area else 24 if n8 else 0
 extra_n=1 if reserved_area else 2 if n8 else 0
 flags=0x0004 if reserved_area else 0x0003 if n8 else 0
 coff_files=36+i4+8*folders;g7=16+len(member_name)+1
 data_start=coff_files+g7*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();n6=[];kG=[];dT=0
 fE=0;kO=0;decoded=[];ok=True;qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dT+=data_bits;fE+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n6.append((ei,m,"cab",data_mode,m,8*g7,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 total_blocks=sum(r["blocks"]for r in kG)
 h0=sum(r["stored"]for r in kG)
 total_bytes=data_start+h0+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jb:
  for row in kG:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bS=[r["blocks"]for r in kG]if jb else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if n8 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dT,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fE}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hP=0 if directory else dT
 if container_mode=="data_only":
  total=hP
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
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0]
 i9=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,ny,folder_starts[0],total_blocks,gf,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(o7(total_bytes)),tuple(o7(
  coff_files)),tuple(o7(folder_starts[0])),tuple(o6(
  total_blocks)),tuple(o6(gf)),tuple(o7(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(n6)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(o7(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  h0,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,i9,i9,first["blocks"]),
  "trailer_hex":(tuple(o7(0)),tuple(o6(i9)),tuple(
  o6(i9))),"magic":eg,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":g7,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gf
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bS),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rp=(0x60,0xEA)
def o4(value):
 return int(value).to_bytes(2,"little")
def o5(value):
 return int(value).to_bytes(4,"little")
def o3(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pm(seq,method=0,nn=None,extended=False,dP=0
 ,file_comment=0,nZ="primary",container_mode="primary",data_mode=
 "wlit",kX=None):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="x"
 elif nZ=="long":
  member_name="a"*101
 elif nZ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gS="identifiers.arj";directory=nZ=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lN={"volume":0x04,"chapter":0x08}.get(nn,0)
 file_flags=0x01 if nn=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if dP else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gS)+1+dP+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();n6=[];kG=[];dT=0
 fE=0;kO=0;decoded=[];ok=True;qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dT+=data_bits;fE+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n6.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 h0=sum(r["stored"]for r in kG)
 total_bytes=main_block+files*file_block+h0+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gS),"main_name_nul":8
  ,"main_comment":8*dP,"main_comment_nul":8,"main_crc":32,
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
  directory else dT,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fE,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hP=0 if directory else dT
 if container_mode=="data_only":
  total=hP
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
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0];archive_blocks=files+2
 lL=(o4(0xEA60)+o4(30)+bytes([30,11,1,2,lN,0,
  2,0])+o5(0)+o5(0)+o5(total_bytes)+o5(0)+
  o4(0)+o4(0)+bytes([0,0]))
 assert len(lL)==34
 main_crc=o3(lL+gS.encode()+b"\x00"+b"c"*
  dP+b"\x00")
 k4=(o4(0xEA60)+o4(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+o5(0)+o5(first["stored"])+
  o5(first["stored"])+o5(o3(first["payload"]))+o4
  (0)+o4(0x20)+o4(0))
 assert len(k4)==34
 file_crc=o3(k4+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lN,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  o3(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lL),tuple(gS.encode()),(0,),tuple(
  o5(main_crc)),tuple(k4),tuple(member_name.encode()),(0,),
  tuple(o5(file_crc)),tuple(o4(0xEA60)+o4(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(n6),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(o5(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  h0,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lN,file_flags),"trailer_hex":(
  tuple(o4(0xEA60)),tuple(o4(0)),tuple(o5(main_crc))),
  "magic":rp,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lN,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
ig="-lh0-"
def pb(value):
 return int(value).to_bytes(2,"little")
def pd(value):
 return int(value).to_bytes(4,"little")
def kh(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def fq(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def p8(seq,method="-lh0-",level=1,fK=None,nZ=
 "primary",container_mode="primary",data_mode="wlit",kX=None):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="x"
 elif nZ=="long":
  member_name="a"*101
 elif nZ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=nZ=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fq(fK)
 extra_n=1 if fK else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cC=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 kG=[];dT=0;fE=0;kO=0;decoded=[];ok=True
 qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dT+=data_bits;fE+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n6.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 h0=sum(r["stored"]for r in kG)
 total_bytes=files*header_block+h0+1;rZ=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rZ*files,"os_id":8*rZ*files,"extended_size":16*rZ*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dT,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fE,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hP=0 if directory else dT
 if container_mode=="data_only":
  total=hP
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
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0];archive_blocks=files+1
 crc16=kh(first["payload"])
 body=(method.encode()+pd(first["stored"])+pd(first["stored"]
  )+pd(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pb(crc16)+b"U"+pb(len(extended_data)))
 assert len(body)==cC;checksum=sum(body)%256
 mb=(pb(cC)if level==2 else bytes([
  cC]))
 header_bytes=(mb+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cC,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mb),(checksum,),tuple(method.encode()),tuple(
  pd(first["stored"])),tuple(member_name.encode()),tuple(pb(
  crc16)),(0x55,)if level else(),tuple(pb(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(n6),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h0,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pb(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
ia=2;h9=0x1A
def o1(value):
 return int(value).to_bytes(2,"little")
def o2(value):
 return int(value).to_bytes(4,"little")
def j8(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pl(seq,method=2,nZ="primary",container_mode="primary",
 data_mode="wlit",kX=None):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="x"
 elif nZ=="long13":
  member_name="a"*13
 elif nZ=="truncated":
  member_name=("a"*101)[:13]
 elif nZ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 k3=member_name[:13];sp=13-len(k3)
 directory=nZ=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();n6=[];kG=[];dT=0
 fE=0;kO=0;decoded=[];ok=True;qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dT+=data_bits;fE+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n6.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 h0=sum(r["stored"]for r in kG)
 total_bytes=files*header_block+h0+2
 split={"marker":8*files,"method":8*files,"filename":8*len(k3)*
  files,"nul_padding":8*sp*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dT,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fE,
  "end_marker":16}
 total=sum(split.values());hP=0 if directory else dT
 if container_mode=="data_only":
  total=hP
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
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0];archive_blocks=files+1
 crc16=j8(first["payload"]);field=k3.encode()+bytes(sp)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+o2(first["stored"])+
  o1(0x0021)+o1(0)+o1(crc16)+o2(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,k3,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(k3),sp,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(o2(first["stored"
  ])),tuple(o1(0x0021)),tuple(o1(crc16)),tuple(o2(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(n6),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h0,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sp,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(o1(crc16))),"magic":(
  0x1A,method),"namesize":len(k3),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(k3),sp),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
ii=0;oY=0xFDC4A7DC
def pg(value):
 return int(value).to_bytes(2,"little")
def pj(value):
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
def kr(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rn(seq,method=0,nZ="primary",container_mode="primary",
 data_mode="wlit",kX=None,dP=0,fI=0,
 s4=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="x"
 elif nZ=="long13":
  member_name="a"*13
 elif nZ=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 k3=member_name[:13];sp=13-len(k3);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if dP else 0)+(1 if fI else 0)+(1 if
  s4 else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();n6=[];kG=[];dT=0
 fE=0;kO=0;decoded=[];ok=True;qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dT+=data_bits;fE+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n6.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 h0=sum(r["stored"]for r in kG)
 i4=dP+files*(fI+s4)
 total_bytes=archive_block_bytes+dP+files*header_block+i4\
  -dP+h0
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(k3)*files,
  "nul_padding":8*sp*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  i4,"data_bits":0 if directory else dT,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fE}
 total=sum(split.values());hP=0 if directory else dT
 gR=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 kW=tuple(k for k in split if k not in gR and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gR)
  for k in gR:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in kW)
  for k in kW:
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
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0];archive_blocks=files+1
 crc16=kq(first["payload"]);field=k3.encode()+bytes(sp)
 assert len(field)==13;first_offset=archive_block_bytes+dP;offsets=[]
 pos=first_offset
 for r in kG:
  offsets.append(pos);pos+=header_block+s4+fI+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kq(first["payload"])
 crc32=kr(first["payload"])
 bP=archive_block_bytes if dP else 0
 cx=(offsets[0]+header_block+s4 if fI else
  0)
 next_offset=offsets[1]if files>1 else 0
 fD=(pj(oY)+pj(first_offset)+pj(0)+
  bytes([2,10])+pj(bP)+pg(dP)+
  bytes(12)+bytes(2))
 assert len(fD)==34
 i0=(pj(oY)+pj(next_offset)+pj(offsets[0
  ])+pg(0x0021)+pg(0)+pg(crc16)+pj(first["stored"
  ])+pj(first["stored"])+bytes([2,10,deleted,0])+pj(
  cx)+pg(fI)+field+bytes([s4,0])+
  pj(crc32)+bytes(1))
 assert len(i0)==header_block;header_bytes=fD+i0
 checksum=crc16
 header_vals=(oY,first_offset,0,2,10,bP,
  dP,12,oY,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cx,
  fI,k3,s4,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(k3),sp,13,method)
 header_hex=(tuple(pj(oY)),tuple(pj(first_offset)),
  tuple(pj(0)),(2,),(10,),tuple(pj(bP)),
  tuple(pg(dP)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pj(oY)),tuple(pj(next_offset)),tuple(pj(
  offsets[0])),tuple(pg(0x0021)),tuple(pg(0)),tuple(pg(
  crc16)),tuple(pj(first["stored"])),tuple(pj(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pj(cx)),tuple(
  pg(fI)),tuple(field),(s4,),(0,),tuple(pj(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(n6),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sp,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pg(crc16))),"magic":(
  oY,),"namesize":len(k3),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(k3),sp),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
j2=b"PACK"
def pe(value):
 return int(value).to_bytes(4,"little")
def qF(seq,nZ="primary",container_mode="primary",data_mode=
 "wlit",kX=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="x"
 elif nZ=="long56":
  member_name="a"*56
 elif nZ=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 k3=member_name[:56];sp=56-len(k3);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 kG=[];dT=0;fE=0;kO=0;decoded=[];ok=True
 qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dT+=data_bits;fE+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n6.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 h0=sum(r["stored"]for r in kG);i4=0
 total_bytes=archive_block_bytes+h0+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(k3)*files,"nul_padding":8*sp*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dT,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fE}
 total=sum(split.values());hP=dT
 gR=("magic","directory_offset","directory_length")
 kW=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gR)
  for k in gR:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kW)
  for k in kW:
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
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0];archive_blocks=files+1
 field=k3.encode()+bytes(sp);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kG:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kG:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fD=(j2+pe(dir_offset)+pe(dir_length))
 assert len(fD)==12
 i0=(field+pe(offsets[0])+pe(first["stored"]))
 assert len(i0)==header_block;header_bytes=fD+i0
 header_vals=("PACK",dir_offset,dir_length,k3,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  k3),sp,56,0,layout,data_mode)
 header_hex=(tuple(j2),tuple(pe(dir_offset)),tuple(pe
  (dir_length)),tuple(field),tuple(pe(offsets[0])),tuple(pe(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(n6),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sp,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  k3),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(k3),sp),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
j4=b"PWAD"
def pf(value):
 return int(value).to_bytes(4,"little")
def rh(seq,nZ="primary",lK="primary",container_mode=
 "primary",data_mode="wlit",kX=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="X"
 elif nZ=="lower":
  member_name="identifi"
 elif nZ=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 k3=member_name[:8];sp=8-len(k3)
 magic=b"IWAD"if lK=="iwad"else j4;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 kG=[];dT=0;fE=0;kO=0;decoded=[];ok=True
 qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dT+=data_bits;fE+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n6.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 h0=sum(r["stored"]for r in kG);i4=0
 total_bytes=archive_block_bytes+h0+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(k3)*files,"nul_padding":8*
  sp*files,"extra_entry":0,"data_bits":dT,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fE}
 total=sum(split.values());hP=dT
 gR=("magic","numlumps","infotableofs")
 kW=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gR)
  for k in gR:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kW)
  for k in kW:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0];archive_blocks=files+1
 field=k3.encode()+bytes(sp);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kG:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kG:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fD=(magic+pf(files)+pf(dir_offset))
 assert len(fD)==12
 i0=(pf(offsets[0])+pf(first["stored"])+field)
 assert len(i0)==header_block;header_bytes=fD+i0
 header_vals=(magic.decode(),files,dir_offset,k3,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  k3),sp,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pf(files)),tuple(pf(
  dir_offset)),tuple(pf(offsets[0])),tuple(pf(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(n6),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sp,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(k3),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  k3),sp),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ej=b"KenSilverman"
def o8(value):
 return int(value).to_bytes(4,"little")
def pU(seq,nZ="primary",q2="primary",container_mode=
 "primary",data_mode="wlit",kX=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="X.DAT"
 elif nZ=="lower":
  member_name="identifi.dat"
 elif nZ=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 k3=member_name[:12];sp=12-len(k3)
 signature=b"kensilverman"if q2=="lower_sig"else ej;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 kG=[];dT=0;fE=0;kO=0;decoded=[];ok=True
 qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dT+=data_bits;fE+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n6.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 h0=sum(r["stored"]for r in kG);i4=0
 total_bytes=archive_block_bytes+h0+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(k3)*files
  ,"nul_padding":8*sp*files,"size":32*files,"extra_entry":0,
  "data_bits":dT,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fE}
 total=sum(split.values());hP=dT
 gR=("signature","numfiles");kW=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gR)
  for k in gR:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kW)
  for k in kW:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0];archive_blocks=files+1
 field=k3.encode()+bytes(sp);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in kG:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in kG:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fD=(signature+o8(files));assert len(fD)==16
 i0=(field+o8(first["stored"]));assert len(i0)==header_block
 header_bytes=fD+i0
 header_vals=(signature.decode(),files,dir_offset,k3,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  k3),sp,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(o8(files)),tuple(o8(
  dir_offset)),tuple(field),tuple(o8(first["stored"])),tuple(
  o8(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(n6),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sp,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(k3),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  k3),sp),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
el=b"DHF"
def o9(value):
 return int(value).to_bytes(4,"little")
def pX(seq,nZ="primary",q2="primary",container_mode=
 "primary",data_mode="wlit",kX=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 size=kX
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nZ=="short":
  member_name="X.DAT"
 elif nZ=="lower":
  member_name="identifiers.d"
 elif nZ=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 k3=member_name[:13];sp=13-len(k3)
 signature=b"dhf"if q2=="lower_sig"else el;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n6=[]
 kG=[];dT=0;fE=0;kO=0;decoded=[];ok=True
 qH=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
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
  kG.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dT+=data_bits;fE+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n6.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
   elements.append((len(elements)+1,ei,"literal",qH+t+1,1,(x,index[
    x]),charge,kO))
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
  qH+=m
 h0=sum(r["stored"]for r in kG);i4=0
 total_bytes=archive_block_bytes+h0+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(k3)*files
  ,"nul_padding":8*sp*files,"size":32*files,"extra_entry":0,
  "data_bits":dT,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fE}
 total=sum(split.values());hP=dT
 gR=("signature","numfiles");kW=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gR)
  for k in gR:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kW)
  for k in kW:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kG[0];archive_blocks=files+1
 field=k3.encode()+bytes(sp);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in kG:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in kG:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fD=(signature+o9(files));assert len(fD)==7
 i0=(field+o9(first["stored"]));assert len(i0)==header_block
 header_bytes=fD+i0
 header_vals=(signature.decode(),files,dir_offset,k3,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  k3),sp,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(o9(files)),tuple(o9(
  dir_offset)),tuple(field),tuple(o9(first["stored"])),tuple(
  o9(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(n6),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*h0,"packed_bytes":h0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dT,"rep_bits":
  fE,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":h0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sp,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(k3),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  k3),sp),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ie=b"(This file must be converted with BinHex 4.0)"
fg=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fg)==64;assert len(ie)==45
def kd(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dz(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gx(data):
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
def ke(data,qX):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qX and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pY(seq,iA="primary",line_mode="lf",wrap=64,nZ=
 "primary",oA="primary",f7="empty",qW="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if nZ=="short":
  member_name="X.DAT"
 elif nZ=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oz="BINA"if oA=="bina_muse"else"TEXT"
 rG="MUSE"if oA=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qQ=payload if f7=="copy"else b"";name_bytes=member_name.encode()
 lm=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oz.
  encode()+rG.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qQ).to_bytes(4,"big"))
 lg=kd(lm);pE=kd(payload)
 hT=kd(qQ);header=lm+lg.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pE.to_bytes(2,"big")+qQ+hT.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=lm+payload+qQ
 else:
  binary=(header+payload+pE.to_bytes(2,"big")+qQ+hT
   .to_bytes(2,"big"))
 g2=len(binary)
 if qW=="run":
  rle,escaped=gx(binary)
 else:
  rle,escaped=dz(binary)
 oi=len(rle);encoded_chars=(8*oi+5)//6
 qE=encoded_chars*6-8*oi
 acc=int.from_bytes(rle,"big")<<qE if oi else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fg[(acc>>shift)&63])
 rQ="".join(chars).encode();assert len(rQ)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rQ[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 ly=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=ie
 if iA in("no_banner","banner_excluded"):
  iB=b"";iz=0;eP=0
 elif iA=="banner_no_lf":
  iB=banner;iz=8*len(banner);eP=0
 else:
  iB=banner+eol;iz=8*len(banner);eP=8*len(eol)
 if iA=="colons_lfs_excluded":
  text=banner+rQ
  split={"banner":iz,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(iB+b":"+body+b":"+eol)
  split={"banner":iz,"banner_lf":eP,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*ly,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if iA not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if iA=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif iA=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if iA!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rQ:
   ok=False
  rev={c:i for i,c in enumerate(fg)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qE and value&((1<<qE)-1):
   ok=False
  qV=(value>>qE).to_bytes(oi,"big")if oi else b""
  if qV!=rle:
   ok=False
  iL=ke(qV,qW=="run")
  if iL!=binary:
   ok=False
  if container_mode=="no_header":
   fork=iL[:data_bytes]if iL else b""
   rest=iL[data_bytes:]if iL else b""
   if len(rest)!=4+len(qQ):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pE:
    ok=False
   elif rest[2:2+len(qQ)]!=qQ:
    ok=False
   elif int.from_bytes(rest[2+len(qQ):],"big")!=hT:
    ok=False
  elif container_mode=="no_crcs":
   fork=iL[len(lm):len(lm)+data_bytes]if iL else b""
   if iL[:len(lm)]!=lm:
    ok=False
  else:
   if iL[:len(header)]!=header:
    ok=False
   fork=iL[len(header):len(header)+data_bytes]if iL else b""
   tail=iL[len(header)+data_bytes:]if iL else b""
   if len(tail)!=4+len(qQ):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pE:
    ok=False
   elif tail[2:2+len(qQ)]!=qQ:
    ok=False
   elif int.from_bytes(tail[2+len(qQ):],"big")!=hT:
    ok=False
   if kd(lm)!=lg:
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
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(ie.decode(),member_name,0,oz,rG,0,
  data_bytes,len(qQ),lg,pE,hT,g2,
  oi,escaped,encoded_chars,ly,qE,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oz.encode()),tuple(rG.
  encode()),tuple(lg.to_bytes(2,"big")),tuple(pE.to_bytes(2
  ,"big")),tuple(hT.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qQ)),("encoded_chars",encoded_chars),("lines"
  ,ly))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":n6,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*oi,"packed_bytes":oi,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":ji,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":g2,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":g2,"archive_pad_bytes":qE,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(lg,pE,
  hT,escaped),"trailer_hex":(tuple(lg.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(ie.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  ly,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rQ}
def cr(data,oL):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oL=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cq(chars,oL):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oL=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rg(seq,n7="644",nZ="primary",line_mode="lf",
 oL="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if nZ=="short":
  member_name="X.DAT"
 elif nZ=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=n7;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jk=f"begin {perm} {member_name}";jj=jk.encode()+eol
 oK=b"`"if oL=="backtick"else b" ";zero_line=oK+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lU=len(chunks);fH=[];np=0;space_count=0;kQ=[]
 for chunk in chunks:
  enc,pad,spaces=cr(chunk,oL);np+=pad
  space_count+=spaces;fH.append(enc)
  if container_mode=="length_excluded":
   kQ.append(enc)
  else:
   kQ.append(bytes([32+len(chunk)])+enc)
 rQ=b"".join(fH);encoded_chars=len(rQ)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qu=container_mode in("no_header_end","header_end_excluded")
 la=b""if qu else jj;lc=b""if qu else end_line
 body=b"".join(line+eol for line in kQ)
 text=la+body+zero_line+lc
 split={"header":0 if qu else 8*len(jk),"header_lf":0 if
  qu else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lU,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lU,"zero_line":8*len(zero_line),
  "end_line":0 if qu else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hO=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oK:
    length=raw[0]-32;rP=4*((length+2)//3)
    kE=cq(raw[1:1+rP],oL)
    if kE is None or length<1:
     ok=False
     break
    parts.append(kE[:length]);raw=raw[1+rP:]
   if raw!=oK:
    ok=False
   hO=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oK:
    ok=False;dS=lines
   else:
    dS=lines[:-1]
   if len(dS)!=lU:
    ok=False
   parts=[]
   for line in dS:
    if container_mode=="length_excluded":
     kE=cq(line,oL)
     if kE is None:
      ok=False;kE=b""
     parts.append(kE)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kE=cq(line[1:],oL)
     if kE is None:
      ok=False;kE=b""
     parts.append(kE[:length])
   hO=b"".join(parts)
   if container_mode=="length_excluded":
    hO=hO[:data_bytes]
  if hO!=payload:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"uue",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,int(perm),oL,chunk_size,
  data_bytes,lU,len(jj),encoded_chars,np,byte_pad
  ,len(text),lU,lU,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jk.encode()),tuple(oK),tuple(b"end"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("chunks",
  lU),("encoded_chars",encoded_chars),("length_chars",lU)
  ,("text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":n6,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*np,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+np,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+np,"archive_pad_bytes":np,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lU,encoded_chars,np,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"crc32":0,
  "archive_block_bytes":len(jj)+len(zero_line)+len(end_line),
  "dir_offset":len(jj),"dir_length":lU,"offsets":(len(
  jj),),"header_bytes":jj,"uue_text":text,"uue_data":
  payload,"uue_encoded":rQ}
gk=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cu(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jW=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jW+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gk[group])
 return bytes(out),pad,jW
def ct(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gk:
    group=gk.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rj(seq,n7="644",nZ="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if nZ=="short":
  member_name="X.DAT"
 elif nZ=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=n7;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jk=f"begin {perm} {member_name}";jj=jk.encode()+eol
 oK=b" "if alphabet_mode=="uue"else b"+";zero_line=oK+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lU=len(chunks);fH=[];np=0;zero_count=0;kQ=[]
 for chunk in chunks:
  enc,pad,zeros=cu(chunk,alphabet_mode);np+=pad
  zero_count+=zeros;fH.append(enc)
  if container_mode=="length_excluded":
   kQ.append(enc)
  else:
   if alphabet_mode=="uue":
    jo=bytes([32+len(chunk)])
   else:
    jo=gk[len(chunk):len(chunk)+1]
   kQ.append(jo+enc)
 rQ=b"".join(fH);encoded_chars=len(rQ)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qu=container_mode in("no_header_end","header_end_excluded")
 la=b""if qu else jj;lc=b""if qu else end_line
 body=b"".join(line+eol for line in kQ)
 text=la+body+zero_line+lc
 split={"header":0 if qu else 8*len(jk),"header_lf":0 if
  qu else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lU,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lU,"zero_line":8*len(zero_line),
  "end_line":0 if qu else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hO=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oK:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gk:
     length=gk.index(raw[0])
    else:
     length= -1
    rP=4*((length+2)//3)
    kE=ct(raw[1:1+rP],alphabet_mode)
    if kE is None or length<1:
     ok=False
     break
    parts.append(kE[:length]);raw=raw[1+rP:]
   if raw!=oK:
    ok=False
   hO=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oK:
    ok=False;dS=lines
   else:
    dS=lines[:-1]
   if len(dS)!=lU:
    ok=False
   parts=[]
   for line in dS:
    if container_mode=="length_excluded":
     kE=ct(line,alphabet_mode)
     if kE is None:
      ok=False;kE=b""
     parts.append(kE)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gk:
      length=gk.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kE=ct(line[1:],alphabet_mode)
     if kE is None:
      ok=False;kE=b""
     parts.append(kE[:length])
   hO=b"".join(parts)
   if container_mode=="length_excluded":
    hO=hO[:data_bytes]
  if hO!=payload:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"xxe",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lU,len(jj),encoded_chars,np,byte_pad
  ,len(text),lU,lU,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jk.encode()),tuple(oK),tuple(b"end"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("chunks",
  lU),("encoded_chars",encoded_chars),("length_chars",lU)
  ,("text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":n6,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*np,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+np,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+np,"archive_pad_bytes":np,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lU,encoded_chars,np,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"crc32":0,
  "archive_block_bytes":len(jj)+len(zero_line)+len(end_line),
  "dir_offset":len(jj),"dir_length":lU,"offsets":(len(
  jj),),"header_bytes":jj,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rQ,"xxe_alphabet":gk}
def gQ(payload,line_size,i2,container_mode):
 pA={0,10,13,61}
 if i2=="tab":
  pA=pA|{9}
 emitted=bytearray();oC=0;rU=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pn=len(emitted)%line_size==0
  lz=(pn and c in(32,46)and i2!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);oC+=1
  elif c in pA or lz:
   emitted.append(61);emitted.append((c+64)%256);rU+=1
   if lz and c not in pA:
    line_start_escapes+=1
  else:
   emitted.append(c);oC+=1
 return(bytes(emitted),oC,rU,line_start_escapes)
def bD(emitted,container_mode):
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
def oI(seq,line_size=128,nZ="primary",line_mode="crlf",
 i2="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gG(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mR(v))if v else 0
 if nZ=="short":
  member_name="X.DAT"
 elif nZ=="lower":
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
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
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
  jk=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jk=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jd=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jd+=f" pcrc32={crc32:08x}"
 jj=jk.encode()+eol;jc=jd.encode()+eol
 emitted,oC,rU,line_start_escapes=gQ(payload,
  line_size,i2,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"unescaped_bytes":8*oC,
  "escape_introducers":8*(rU-line_start_escapes),"escaped_bytes":8*(
  rU-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*n1,"footer":0 if qu else 8
  *len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   if f"size={data_bytes}"not in jk:
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   if f"crc32={crc32:08x}"not in jd:
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oe=len(emitted)
   while oe>0:
    take=min(line_size,oe);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oe-=take
   if pos!=len(raw):
    ok=False
   hn=b"".join(parts)
  elif not eol:
   hn=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   hn=b"".join(rows)
  if hn!=emitted:
   ok=False
  hO=bD(hn,container_mode)
  if hO is None:
   ok=False;hO=b""
  if hO!=payload:
   ok=False
  if binascii.crc32(hO)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"yenc",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,i2,line_size,
  data_bytes,n1,len(jj),len(emitted),rU,byte_pad,len
  (text),oC,n1,len(emitted),len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("emitted_bytes",len(emitted)),("escape_count",rU),(
  "text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rU,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rU,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rU,"archive_pad_bytes":rU,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(emitted),rU,
  line_start_escapes),"trailer_hex":(tuple(jc),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jj),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jj),
  "main_block":len(jj),"file_block":len(jj),"crc32":
  crc32,"archive_block_bytes":len(jj)+len(jc),
  "dir_offset":len(jj),"dir_length":n1,"offsets":(len(
  jj),),"header_bytes":jj,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oV=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
oW=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def ev(payload,alphabet_mode,hN,container_mode):
 alphabet=oW if alphabet_mode=="urlsafe"else oV;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kP=len(chars);lZ=(-kP)%4
 if hN=="none"or container_mode=="padding_excluded":
  n3=0
 else:
  n3=lZ
 rQ=("".join(chars)+"="*n3).encode()
 return rQ,kP,n3
def be(rQ,alphabet_mode):
 alphabet=oW if alphabet_mode=="urlsafe"else oV
 try:
  text=rQ.decode("ascii")
 except Exception:
  return None
 q4=text.rstrip("=");n3=len(text)-len(q4)
 if n3>2 or"="in q4:
  return None
 if n3 and len(text)%4:
  return None
 if len(q4)%4==1:
  return None
 if any(c not in alphabet for c in q4):
  return None
 padded=q4+"="*((-len(q4))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iH(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,n3=ev(payload,alphabet_mode,
  hN,container_mode)
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"encoded_data_chars":8*kP,
  "padding_chars":8*n3,"encoded_line_crlfs":8*len(eol)*n1,
  "footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=be(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"base64",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,len(rQ),len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("padding_count",n3),(
  "text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"base64_text":text,"base64_data":payload,"base64_encoded":
  rQ}
oT=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oR=("0123456789ABCDEFGHIJKLMNOPQRSTUV");mz={0:0,1:2,2:4,3:5,4:7,5:8}
oS={0:0,2:6,4:4,5:3,7:1}
def er(payload,alphabet_mode,hN,container_mode):
 alphabet=oR if alphabet_mode=="hex"else oT;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mz[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kP=len(chars);lZ=(-kP)%8
 if hN=="none"or container_mode=="padding_excluded":
  n3=0
 else:
  n3=lZ
 rQ=("".join(chars)+"="*n3).encode()
 return rQ,kP,n3
def a9(rQ,alphabet_mode):
 alphabet=oR if alphabet_mode=="hex"else oT
 try:
  text=rQ.decode("ascii").upper()
 except Exception:
  return None
 q4=text.rstrip("=");n3=len(text)-len(q4)
 if"="in q4:
  return None
 rem=len(q4)%8
 if rem not in oS:
  return None
 if n3 and(len(text)%8 or n3!=oS[rem]):
  return None
 if any(c not in alphabet for c in q4):
  return None
 padded=q4+"="*((-len(q4))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iD(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,n3=er(payload,alphabet_mode,
  hN,container_mode)
 if label_mode=="lower_encoded":
  rQ=rQ.lower()
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"encoded_data_chars":8*kP,
  "padding_chars":8*n3,"encoded_line_crlfs":8*len(eol)*n1,
  "footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=a9(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"base32",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,len(rQ),len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("padding_count",n3),(
  "text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"base32_text":text,"base32_data":payload,"base32_encoded":
  rQ}
_B16="0123456789ABCDEF";jY="0123456789abcdef"
def eq(payload,alphabet_mode,hN,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rQ="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rQ=" ".join(pairs)
 elif alphabet_mode=="colon":
  rQ=":".join(pairs)
 elif alphabet_mode=="0x":
  rQ="".join("0x"+p for p in pairs)
 else:
  rQ="".join(pairs)
 raw=rQ.encode()
 return raw,len(raw),0
def a8(rQ,alphabet_mode):
 try:
  text=rQ.decode("ascii")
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
 alphabet=jY if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def iC(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,n3=eq(payload,alphabet_mode,
  hN,container_mode)
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"encoded_data_chars":8*kP,
  "padding_chars":8*n3,"encoded_line_crlfs":8*len(eol)*n1,
  "footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=a8(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"base16",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,len(rQ),len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("padding_count",n3),(
  "text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"base16_text":text,"base16_data":payload,"base16_encoded":
  rQ}
def ex(payload,alphabet_mode):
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
def ew(payload,alphabet_mode,hN,container_mode):
 groups=ex(payload,alphabet_mode)
 if alphabet_mode=="space":
  rQ=b" ".join(groups)
 else:
  rQ=b"".join(groups)
 return rQ,len(rQ),0
def bf(rQ,alphabet_mode):
 try:
  text=rQ.decode("ascii")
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
   if ex(raw,"primary")[0].decode()!=group:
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
def iI(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jk="<~";jd="~>"
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,n3=ew(payload,alphabet_mode,
  hN,container_mode)
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"encoded_data_chars":8*kP,
  "padding_chars":8*n3,"encoded_line_crlfs":8*len(eol)*n1,
  "footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=bf(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"base85",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,len(rQ),len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("padding_count",n3),(
  "text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"base85_text":text,"base85_data":payload,"base85_encoded":
  rQ}
oU=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
ib=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
ic=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cO(alphabet_mode):
 if alphabet_mode=="flickr":
  return ib
 if alphabet_mode=="ripple":
  return ic
 return oU
def et(payload,alphabet_mode,hN,container_mode):
 alpha=cO(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jO="".join(reversed(digits));rQ=alpha[0]*zeros+jO
 if alphabet_mode=="space":
  groups=[rQ[i:i+8]for i in range(0,len(rQ),8)];rQ=" ".join(groups)
 raw=rQ.encode()
 return raw,len(raw)-zeros,zeros
def bb(rQ,alphabet_mode):
 try:
  text=rQ.decode("ascii")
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
 alpha=cO(alphabet_mode)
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
def iF(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,n3=et(payload,alphabet_mode,
  hN,container_mode)
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"encoded_data_chars":8*kP,
  "padding_chars":8*n3,"encoded_line_crlfs":8*len(eol)*n1,
  "footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=bb(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"base58",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,len(rQ),len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("padding_count",n3),(
  "text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"base58_text":text,"base58_data":payload,"base58_encoded":
  rQ}
gm=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
j1=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
j0=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cP(alphabet_mode):
 if alphabet_mode=="upper":
  return j1
 if alphabet_mode=="lower":
  return j0
 return gm
def eu(payload,alphabet_mode,hN,container_mode):
 alpha=cP(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jO="".join(reversed(digits));rQ=alpha[0]*zeros+jO
 if alphabet_mode=="space":
  groups=[rQ[i:i+8]for i in range(0,len(rQ),8)];rQ=" ".join(groups)
 raw=rQ.encode()
 return raw,len(raw)-zeros,zeros
def bc(rQ,alphabet_mode):
 try:
  text=rQ.decode("ascii")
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
 alpha=cP(alphabet_mode)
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
def iG(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,n3=eu(payload,alphabet_mode,
  hN,container_mode)
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"encoded_data_chars":8*kP,
  "padding_chars":8*n3,"encoded_line_crlfs":8*len(eol)*n1,
  "footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=bc(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"base62",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,len(rQ),len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("padding_count",n3),(
  "text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"base62_text":text,"base62_data":payload,"base62_encoded":
  rQ}
jZ=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def es(payload,alphabet_mode,hN,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jZ[d]for d in digits);i+=2
 ld=len(chars);hX=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jZ[d]for d in digits);hX=2
 rQ="".join(chars)
 if alphabet_mode=="space":
  groups=[rQ[j:j+8]for j in range(0,len(rQ),8)];rQ=" ".join(groups)
  if groups:
   ld+=len(groups)-1
 raw=rQ.encode()
 return raw,ld,hX
def ba(rQ,alphabet_mode):
 try:
  text=rQ.decode("ascii")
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
 if any(c not in jZ for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jZ.index(c)for c in text];raw=bytearray()
 pT=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pT,3):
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
def iE(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,n3=es(payload,alphabet_mode,
  hN,container_mode)
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"full_pair_chars":8*kP,
  "final_single_byte_chars":8*n3,"encoded_line_crlfs":8*len(eol)*
  n1,"footer":0 if qu else 8*len(jd),"footer_crlf":
  0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=ba(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"base45",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,rQ.count(b" "),len(jc),len
  (jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("final_single_byte_chars",
  n3),("space_chars",rQ.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"base45_text":text,"space_chars":rQ.count(b" "),
  "base45_data":payload,"base45_encoded":rQ}
j5=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def iw(payload,alphabet_mode,hN,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 n3=(-len(data))%4;padded=data+bytes(n3);chars=[]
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
  chars.extend(j5[d]for d in digits)
 rQ="".join(chars)
 if alphabet_mode=="space":
  groups=[rQ[j:j+8]for j in range(0,len(rQ),8)];rQ=" ".join(groups)
 raw=rQ.encode()
 return raw,len(raw),n3
def bO(rQ,alphabet_mode):
 try:
  text=rQ.decode("ascii")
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
 if any(c not in j5 for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[j5.index(c)for c in text];raw=bytearray()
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
def rl(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,n3=iw(payload,alphabet_mode,
  hN,container_mode)
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"encoded_chars":8*kP,
  "encoded_line_crlfs":8*len(eol)*n1,"footer":0 if qu else 8
  *len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=bO(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)<kY:
   ok=False
  if any(hO[kY:]):
   ok=False
  hO=hO[:kY]
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"z85",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,rQ.count(b" "),len(jc),len
  (jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("zero_pad_bytes",n3),
  ("space_chars",rQ.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"z85_text":text,"space_chars":rQ.count(b" "),
  "z85_data":payload,"z85_encoded":rQ}
fe=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fh(mode):
 if mode=="rev_alpha":
  return fe[::-1]
 return fe
def bT(data,mode):
 alpha=fh(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def ey(payload,alphabet_mode,hN,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rQ,stats=bT(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rQ[j:j+8]for j in range(0,len(rQ),8)];rQ=" ".join(groups)
 raw=rQ.encode()
 return raw,len(raw),stats
def bg(rQ,alphabet_mode):
 try:
  text=rQ.decode("ascii")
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
 alpha=fh(alphabet_mode)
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
 back=bytes(raw);again,_stats=bT(back,alphabet_mode)
 if again!=text:
  return None
 return back
def iJ(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats=ey(payload,alphabet_mode,
  hN,container_mode)
 (rz,rA,pair_count,final_n,final_b,n3)=stats
 if line_size:
  lines=[rQ[i:i+line_size]for i in range(0,len(rQ),line_size)]
 else:
  lines=[rQ]if rQ else[]
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=b"".join(line+eol for line in lines)
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"encoded_chars":8*kP,
  "encoded_line_crlfs":8*len(eol)*n1,"footer":0 if qu else 8
  *len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  if not eol:
   ho=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n1:
    ok=False
   ho=b"".join(rows)
  if ho!=rQ:
   ok=False
  hO=bg(ho,alphabet_mode)
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"base91",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),len(rQ),n3,byte_pad,
  len(text),kP,n1,rQ.count(b" "),len(jc),len
  (jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",len(rQ)),("final_flush_chars",
  n3),("space_chars",rQ.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rz),("chunk14_count",rA),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,len(rQ),n3,kP)
  ,"trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"base91_text":text,"space_chars":rQ.count(b" "),
  "base91_data":payload,"base91_encoded":rQ}
def ir(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=ir(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mF(data,i,cur,limit,mode):
 b=data[i];ln=ir(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def eH(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mF(data,i,len(cur),limit,mode)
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
def kl(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eH(data,alphabet_mode,line_size,eol)
def dD(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nE):
   return None
  px=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rE=row[:-1]
   else:
    rE=row
   if rE[-1:]in(b" ",b"\t"):
    return None
   px.append(rE)
 else:
  px=[];pos=0
  for j,ln in enumerate(nE):
   rE=body[pos:pos+ln]
   if len(rE)!=ln:
    return None
   pos+=ln
   if j<len(nE)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rE[-1:]in(b" ",b"\t"):
    return None
   px.append(rE)
  if pos!=len(body):
   return None
 if[len(c)for c in px]!=nE:
  return None
 text=b"".join(px)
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
 back=bytes(out);again,_c,_s,_l=eH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sB(seq,line_size=76,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=kl(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"literal_chars":8*nG,"escaped_triplets"
  :24*nj,"literal_space_tab":8*jq,"escaped_space_tab":24*
  i3,"soft_breaks":8*n3,"soft_break_crlfs":8*len(eol)*
  n3,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qu
  else 8*len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=dD(ho,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"qp",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("soft_breaks",n3),(
  "literal_space_tab",jq),("text_bytes",len(text)),(
  "literal_count",nG),("escaped_count",nj),(
  "escaped_space_tab",i3),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"qp_text":text,"space_chars":jq,"qp_data":payload,
  "qp_encoded":rQ}
j3=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
oX=set(b"!$&'()*+,;=")
def gB(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in j3:
  return True
 if mode=="subdelims"and byte in oX:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kj(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gB(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dC(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kj(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 n3=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],n3,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def iq(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dC(data,alphabet_mode,line_size,eol)
def cW(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nE):
   return None
  px=rows
 else:
  px=[];pos=0
  for ln in nE:
   rE=body[pos:pos+ln]
   if len(rE)!=ln:
    return None
   pos+=ln;px.append(rE)
  if pos!=len(body):
   return None
 if[len(c)for c in px]!=nE:
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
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
  elif gB(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dC(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qG(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=iq(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"literal_chars":8*nG,"percent_triplets"
  :24*nj,"line_crlfs":8*len(eol)*n3,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qu else 8*len(jd),
  "footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=cW(ho,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1)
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"pct",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "space_count",jq),("text_bytes",len(text)),("literal_count",
  nG),("escaped_count",nj),("plus_count",i3),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"pct_text":text,"space_chars":jq,"pct_data":
  payload,"pct_encoded":rQ}
def gE(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gD(data,mode):
 offset=gE(mode)
 return"".join(chr(offset+byte)for byte in data)
def eG(data,mode):
 mapped=gD(data,mode)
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
def cX(data,mode,line_size,eol):
 raw=eG(data,mode);mapped=gD(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qw=len(mapped)-basic
 r1=raw.count(b"-");hr=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qw,r1,hr,n3,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cX(data,alphabet_mode,line_size,eol)
def cg(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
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
 offset=gE(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n9(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=gC(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"punycode_body_chars":8*(kP-
  jq),"delimiter_hyphens":8*jq,"line_crlfs":8*len(eol)*
  n3,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qu
  else 8*len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=cg(ho,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"puny",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "delimiter_hyphens",jq),("text_bytes",len(text)),(
  "basic_count",nG),("nonbasic_count",nj),(
  "first_hyphen_pos",i3),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"puny_text":text,"hyphen_chars":jq,"puny_data":
  payload,"puny_encoded":rQ}
def gP(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gO(data,mode):
 offset=gP(mode)
 return"".join(chr(offset+byte)for byte in data)
rq=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gL(ch,mode):
 if mode=="optional":
  return ch in rq
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gN(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rq:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rq and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def eM(data,mode):
 mapped=gO(data,mode)
 if mode=="optional":
  return gN(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kp(raw,mode):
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
def c8(data,mode,line_size,eol):
 raw=eM(data,mode);mapped=gO(data,mode)
 direct=sum(1 for ch in mapped if gL(ch,mode));sQ=len(mapped)-direct
 starts,terms=kp(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sQ,len(starts),starts[0]if starts else-1,n3,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c8(data,alphabet_mode,line_size,eol)
def co(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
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
 offset=gP(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=c8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oD(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=gM(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"utf7_body_chars":8*(kP-jq-
  mf),"shift_starts":8*jq,"shift_terminators":8*
  mf,"line_crlfs":8*len(eol)*n3,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qu else 8*len(jd),
  "footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=co(ho,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"utf7",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "shift_starts",jq),("text_bytes",len(text)),("direct_count",
  nG),("shifted_count",nj),("first_shift_pos",i3),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mf),("shift_start_positions",oq),(
  "shift_terminator_positions",q9))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"utf7_text":text,"shift_chars":jq,"utf7_data":
  payload,"utf7_encoded":rQ}
def gK(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gJ(byte,mode):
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
def eL(data,mode):
 return"".join(gJ(byte,mode)for byte in data).encode("ascii")
def ko(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nt=0;i=0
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
    nt+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 mL=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-mL-u_count-nt
 return(mL,u_count,esc,first,nt,tuple(dist),other)
def c7(data,mode,line_size,eol):
 raw=eL(data,mode)
 (mL,u_count,esc,first,nt,dist,other)=ko(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mL,u_count,esc,first,n3,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nt,
  dist,other)
 return body,encoded_chars,stats,lines
def gI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c7(data,alphabet_mode,line_size,eol)
def cn(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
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
 back=bytes(out);again,_c,_s,_l=c7(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oB(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=gI(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"backslash_chars":8*nG,"u_chars":8*
  nj,"hex_digit_chars":8*mf,"other_body_chars":8*q9,
  "line_crlfs":8*len(eol)*n3,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=cn(ho,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"uesc",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("backslash_count"
  ,nG),("u_count",nj),("first_escape_pos",i3),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mf),("hex_digit_distribution",oq),(
  "other_body_chars",q9))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"uesc_text":text,"escape_chars":jq,"uesc_data":
  payload,"uesc_encoded":rQ}
def gv(byte,mode):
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
def eD(data,mode):
 return"".join(gv(byte,mode)for byte in data).encode("ascii")
def fo(mode):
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
def kc(raw,mode):
 dist=[0]*16;ent=0;first= -1;nt=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fo(mode);i=0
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
     nt+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nt-semi
 return(amp,hash_count,ent,first,nt,tuple(dist),other,x_count,semi
  )
def cU(data,mode,line_size,eol):
 raw=eD(data,mode)
 (amp,hash_count,ent,first,nt,dist,other,x_count,semi)=kc(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,n3,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nt,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gu(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cU(data,alphabet_mode,line_size,eol)
def ce(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fo(mode)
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
 back=bytes(out);again,_c,_s,_l=cU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ns(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=gu(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,x_count,
  l8)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"ampersand_chars":8*nG,"hash_chars":8*
  nj,"x_chars":8*x_count,"hex_digit_chars":8*mf,
  "semicolon_chars":8*l8,"other_body_chars":8*q9,
  "line_crlfs":8*len(eol)*n3,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=ce(ho,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"hent",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "entity_count",jq),("text_bytes",len(text)),("ampersand_count"
  ,nG),("hash_count",nj),("first_entity_pos",i3),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mf),("hex_digit_distribution",oq),(
  "other_body_chars",q9),("x_count",x_count),("semicolon_count",
  l8),("body_chars",kP))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"hent_text":text,"entity_chars":jq,"hent_data":
  payload,"hent_encoded":rQ}
def ik(byte,mode):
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
def fi(data,mode):
 return"".join(ik(byte,mode)for byte in data).encode("ascii")
def gs(mode):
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
def mB(raw,mode):
 dist=[0]*16;ent=0;first= -1;nt=0;mL=0;r7=0;space=0
 pat=gs(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mL+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));r7+=lead
   for c in digits:
    nt+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mL-nt-space
 return(mL,r7,ent,first,nt,tuple(dist),other,space,
  nt-r7)
def du(data,mode,line_size,eol):
 raw=fi(data,mode)
 (mL,r7,ent,first,nt,dist,other,space,qR)=mB(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mL,r7,ent,first,n3,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nt,
  dist,other,space,qR)
 return body,encoded_chars,stats,lines
def ij(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return du(data,alphabet_mode,line_size,eol)
def cR(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gs(mode)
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
 back=bytes(out);again,_c,_s,_l=du(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pB(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=ij(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,x_count,
  l8)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"backslash_chars":8*nG,
  "leading_zero_hex_digit_chars":8*nj,"other_hex_digit_chars":8*
  l8,"space_chars":8*x_count,"other_body_chars":8*q9,
  "line_crlfs":8*len(eol)*n3,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=cR(ho,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"css",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("backslash_count"
  ,nG),("leading_zero_hex_digit_count",nj),(
  "first_escape_pos",i3),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mf),(
  "hex_digit_distribution",oq),("other_body_chars",q9),(
  "space_count",x_count),("other_hex_digit_count",l8),(
  "body_chars",kP))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"css_text":text,"escape_chars":jq,"css_data":
  payload,"css_encoded":rQ}
def kg(byte,mode):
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
def gy(data,mode):
 return"".join(kg(byte,mode)for byte in data).encode("ascii")
def io(mode):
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
def pa(raw,mode):
 dist=[0]*16;ent=0;first= -1;nt=0;mL=0;u_count=0;brace=0;nl=0
 pat=io(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mL+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nl+=1
   for c in digits:
    nt+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mL-u_count-brace-nt
 return(mL,u_count,ent,first,nt,tuple(dist),other,brace,
  nl)
def eE(data,mode,line_size,eol):
 raw=gy(data,mode)
 (mL,u_count,ent,first,nt,dist,other,brace,nl)=pa(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mL,u_count,ent,first,n3,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nt,
  dist,other,brace,nl)
 return body,encoded_chars,stats,lines
def kf(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eE(data,alphabet_mode,line_size,eol)
def dA(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=io(mode)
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
 back=bytes(out);again,_c,_s,_l=eE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def r5(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=kf(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,x_count,
  l8)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"backslash_chars":8*nG,"u_chars":8*
  nj,"brace_chars":8*x_count,"hex_digit_chars":8*mf,
  "other_body_chars":8*q9,"line_crlfs":8*len(eol)*n3,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qu else 8*
  len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=dA(ho,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"js",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("backslash_count"
  ,nG),("u_count",nj),("first_escape_pos",i3),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mf),("hex_digit_distribution",oq),(
  "other_body_chars",q9),("brace_count",x_count),(
  "first_hex_digit_one_count",l8),("body_chars",kP))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"js_text":text,"escape_chars":jq,"js_data":payload
  ,"js_encoded":rQ}
def fw(byte,mode):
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
def dJ(data,mode):
 return"".join(fw(byte,mode)for byte in data).encode("ascii")
def eJ(mode):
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
def it(raw,mode):
 dist=[0]*16;ent=0;first= -1;nt=0;mL=0;x_count=0;brace=0;nl=0
 pat=eJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mL+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nl+=1
   for c in digits:
    nt+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mL-x_count-brace-nt
 return(mL,x_count,ent,first,nt,tuple(dist),other,brace,
  nl)
def ck(data,mode,line_size,eol):
 raw=dJ(data,mode)
 (mL,x_count,ent,first,nt,dist,other,brace,nl)=it(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mL,x_count,ent,first,n3,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nt,
  dist,other,brace,nl)
 return body,encoded_chars,stats,lines
def fv(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ck(data,alphabet_mode,line_size,eol)
def b3(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eJ(mode)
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
 back=bytes(out);again,_c,_s,_l=ck(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def l5(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=fv(payload,alphabet_mode,
  line_size,eol)
 (nG,nj,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,x_count,
  l8)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"backslash_chars":8*nG,"x_chars":8*
  nj,"brace_chars":8*x_count,"hex_digit_chars":8*mf,
  "other_body_chars":8*q9,"line_crlfs":8*len(eol)*n3,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qu else 8*
  len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=b3(ho,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"regex",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("backslash_count"
  ,nG),("x_count",nj),("first_escape_pos",i3),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mf),("hex_digit_distribution",oq),(
  "other_body_chars",q9),("brace_count",x_count),(
  "first_hex_digit_one_count",l8),("body_chars",kP))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"regex_text":text,"escape_chars":jq,"regex_data":
  payload,"regex_encoded":rQ}
em={}
def ro(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gl(packed_bytes,n,coder="lzma2",nZ="identifiers",bcj
 =False,i5=False,files=1,folders=None,fQ=None,
 hs=None):
 if folders is None:
  folders=1;fQ=[packed_bytes];hs=[n]
 pack=(1+ro(0)+ro(folders)+1+sum(ro(x)for x in
  fQ)+1+1+4*folders+1)
 if coder=="lzma1":
  ha=1+3+ro(5)+5
 elif coder=="copy":
  ha=1+1
 else:
  ha=1+1+ro(1)+1
 if bcj:
  ha+=1+4
 unpack=(1+1+ro(folders)+1+folders*(ro(2 if bcj else 1)+
  ha)+1+sum(ro(x)for x in hs)+(ro(n)if bcj
  else 0)+1+1+4*folders+1)
 if nZ=="none":
  name_prop=0;name_bytes=0
 elif nZ=="x":
  name_bytes=4;name_prop=1+ro(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+ro(1+24*files)+1+24*files
 k5=(1+ro(files)+name_prop+(32 if i5 else 0)+1)
 total=1+1+pack+unpack+1+k5+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":k5,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jL(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jS=False,qO=4,coder="lzma2",
 container_mode="primary",nZ="identifiers",solid=None,bcj=False,
 i5=False):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 wlit=max(1,mR(v))if v else 0
 nc=chunk_size if coder=="lzma2"else max(1,n)
 kH=[seq[i:i+nc]for i in range(0,n,nc)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dn=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;d0=0;hM=0
 packed_bits=0;kO=0;decoded=[];ok=True;fQ=[]
 for ci,chunk in enumerate(kH):
  base=ci*nc;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;ji=0;counts["uncompressed_chunk"]+=1
   kO+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kO))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hM+=pad;packed_bits+=payload+pad
   fQ.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,ji,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=ki(chunk,i,window,max_len,overlap,jS)
   hm=ell<min_match
   if lazy and not hm and i+1<m:
    pL,_dn=ki(chunk,i+1,window,max_len,overlap,jS)
    if pL>=ell+1:
     hm=True
   if hm:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qO>0 else[];tokens=[];mg=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    p6=mR(ell)
    if qO>0 and arg in ring:
     slot=ring.index(arg);charge=4+p6;tkind="rep_match"
    else:
     slot= -1;charge=20+p6;tkind="explicit_match"
    if qO>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qO:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mg+=charge
  if coder=="lzma1":
   choice="lzma";ji=0;payload=mg+32;pad=(-payload)%8;sN=0
   reset="lzma1"
  else:
   hE=mg+32;qi=(-hE)%8;fc=m*wlit
   mk=(-fc)%8
   if 48+hE+qi<=24+fc+mk:
    choice="lzma"
   else:
    choice="uncompressed"
   sN=(24+fc+mk-(48+hE+qi))
   if choice=="lzma":
    ji=48;payload=hE;pad=qi;reset="dict+state+props"
   else:
    ji=24;payload=fc;pad=mk;reset="uncompressed"
    sN= -sN
  chunk_headers+=ji;hM+=pad;packed_bits+=ji+payload+pad
  fQ.append((ji+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   ji,payload,pad,sN))
  if choice=="lzma":
   dn+=mg;d0+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    kO+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kO))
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
   uncomp_bits+=payload;kO+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kO))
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
 if solid=="nonsolid"and len(kH)>1:
  end_control=8*len(kH)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gl(packed_bytes,n,coder=coder,nZ=nZ,bcj=
   bcj,i5=i5,files=files,folders=len(kH)or 1,
   fQ=fQ or[0],hs=[len(c)for c in
   kH]or[0])
 else:
  meta=gl(packed_bytes,n,coder=coder,nZ=nZ,bcj=
   bcj,i5=i5,files=files)
 signature=256;f0=8*meta["bytes"]
 if container_mode=="encoded_header":
  rY=meta["bytes"];fT=24+8*rY+8
  enc=gl(fT//8,rY);nf=1+enc["pack"]+enc["unpack"]+1
  f0=8*nf+fT
  meta=dict(meta,bytes=nf,encoded_header_packed=fT)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  f0=0
 elif container_mode=="no_container":
  signature=0;f0=0
 ge=dn+uncomp_bits
 split={"signature":signature,"metadata":f0,"chunk_headers":
  chunk_headers,"tokens":ge,"end_marker":d0,
  "padding":hM,"end_control":end_control}
 total=sum(split.values());payload=ge+d0;header=total-payload
 fixed=total-ge
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kH),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
em={}
def fy(byte,mode):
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
def dK(data,mode):
 return"".join(fy(byte,mode)for byte in data).encode("ascii")
def eK(mode):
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
def iu(raw,mode):
 dist=[0]*16;ent=0;first= -1;nt=0;dollar=0;quote=0;mL=0;u_count=0
 zero=0;one=0;pat=eK(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mL+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nt+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mL-u_count-zero-one-nt
 return(dollar,quote,mL,u_count,zero,one,ent,first,nt,tuple
  (dist),other)
def cl(data,mode,line_size,eol):
 raw=dK(data,mode)
 (dollar,quote,mL,u_count,zero,one,ent,first,nt,dist,other)\
  =iu(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mL,u_count,zero,one,ent,first,n3,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nt,dist,other)
 return body,encoded_chars,stats,lines
def fx(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cl(data,alphabet_mode,line_size,eol)
def b4(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eK(mode)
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
 back=bytes(out);again,_c,_s,_l=cl(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ma(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=fx(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nG,u_count,zero_count,one_count,
  jq,i3,n3,ka,max_line_len,mean_line_len
  ,mf,oq,q9)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nG,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mf,"other_body_chars":8*q9,"line_crlfs":8*len(eol)*
  n3,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qu
  else 8*len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=b4(ho,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"shell",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nG)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",i3),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mf),(
  "hex_digit_distribution",oq),("other_body_chars",q9),(
  "body_chars",kP))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"shell_text":text,"escape_chars":jq,"shell_data":
  payload,"shell_encoded":rQ}
go=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def ft(byte,mode):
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
def dB(data,mode):
 return"".join(ft(byte,mode)for byte in data).encode("ascii")
def eF(mode):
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
def ip(raw,mode):
 lX=mode in go;dist=[0]*(8 if lX else 16);ent=0;first= -1
 dollar=0;quote=0;mL=0;u_count=0;x_count=0;jw=0;nt=0
 pat=eF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mL+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lX:
    jw+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nt+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mL-u_count-x_count-jw-nt
 return(dollar,quote,mL,u_count,x_count,jw,ent,first,
  nt,tuple(dist),other)
def cf(data,mode,line_size,eol):
 raw=dB(data,mode)
 (dollar,quote,mL,u_count,x_count,jw,ent,first,nt,
  dist,other)=ip(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ft(byte,mode).encode("ascii")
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
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mL,u_count,x_count,jw,ent,first,
  n3,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nt,dist,other)
 return body,encoded_chars,stats,lines
def fr(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cf(data,alphabet_mode,line_size,eol)
def bY(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eF(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in go:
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
 back=bytes(out);again,_c,_s,_l=cf(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lW(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=fr(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nG,u_count,x_count,octal_digit_count,
  jq,i3,n3,ka,max_line_len,mean_line_len
  ,mf,oq,q9)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nG,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mf,"other_body_chars":8*q9,"line_crlfs":8*len(eol)*
  n3,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qu
  else 8*len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=bY(ho,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"octal",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nG)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",i3),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mf),("digit_distribution",oq),("other_body_chars",
  q9),("body_chars",kP))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"octal_text":text,"escape_chars":jq,"octal_data":
  payload,"octal_encoded":rQ}
cN=("octalesc",)
def im(byte,mode):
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
def fp(data,mode):
 return"".join(im(byte,mode)for byte in data).encode("ascii")
def gw(mode):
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
def mD(raw,mode):
 lX=mode in cN;dist=[0]*(8 if lX else 16);ent=0
 first= -1;dollar=0;quote=0;mL=0;u_count=0;x_count=0;jw=0;nt=0
 pat=gw(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mL+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lX:
    jw+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nt+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mL-u_count-x_count-jw-nt
 return(dollar,quote,mL,u_count,x_count,jw,ent,first,
  nt,tuple(dist),other)
def dy(data,mode,line_size,eol):
 raw=fp(data,mode)
 (dollar,quote,mL,u_count,x_count,jw,ent,first,nt,
  dist,other)=mD(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=im(byte,mode).encode("ascii")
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
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mL,u_count,x_count,jw,ent,first,
  n3,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nt,dist,other)
 return body,encoded_chars,stats,lines
def il(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dy(data,alphabet_mode,line_size,eol)
def cV(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gw(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cN:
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
 back=bytes(out);again,_c,_s,_l=dy(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pW(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=il(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nG,u_count,x_count,octal_digit_count,
  jq,i3,n3,ka,max_line_len,mean_line_len
  ,mf,oq,q9)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nG,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mf,"other_body_chars":8*q9,"line_crlfs":8*len(eol)*
  n3,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qu
  else 8*len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=cV(ho,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"hex",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nG)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",i3),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mf),("digit_distribution",oq),("other_body_chars",
  q9),("body_chars",kP))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"hex_text":text,"escape_chars":jq,"hex_data":
  payload,"hex_encoded":rQ}
ff=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bF=("octalesc",)
def eB(byte,mode):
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
def cQ(data,mode):
 return"".join(eB(byte,mode)for byte in data).encode("ascii")
def dr(mode):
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
def ez(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gq(raw,mode):
 iN=mode in ff;lX=mode in bF
 if iN:
  dist=[0]*2
 elif lX:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;mL=0;zero_count=0;x_count=0
 jw=0;nt=0;g3=0;pat=dr(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ez(m,mode);b_count+=token.count(98)
   mL+=token.count(92);x_count+=token.count(120)
   if iN:
    g3+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lX:
    jw+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nt+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-mL-zero_count-x_count-jw\
  -nt
 return(b_count,one_count,mL,zero_count,x_count,jw,ent,
  first,nt,tuple(dist),other,g3)
def bU(data,mode,line_size,eol):
 raw=cQ(data,mode)
 (b_count,one_count,mL,zero_count,x_count,jw,ent,first,
  nt,dist,other,g3)=gq(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eB(byte,mode).encode("ascii")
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
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,mL,zero_count,x_count,jw,ent,
  first,n3,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nt,dist,other,g3)
 return body,encoded_chars,stats,lines
def eA(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bU(data,alphabet_mode,line_size,eol)
def bH(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dr(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ez(m,mode)
   if mode in ff:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bF:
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
def iM(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=eA(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nG,zero_count,x_count,octal_digit_count,
  jq,i3,n3,ka,max_line_len,mean_line_len
  ,mf,oq,q9,binary_digit_count)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nG,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mf,"other_body_chars":8*q9,
  "line_crlfs":8*len(eol)*n3,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qu else 8*len(jd),"footer_crlf":0 if
  qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=bH(ho,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"binary",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nG),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",i3),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mf),(
  "digit_distribution",oq),("other_body_chars",q9),(
  "body_chars",kP),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"binary_text":text,"escape_chars":jq,"binary_data"
  :payload,"binary_encoded":rQ}
eh=("primary","boundary","check","minimal","chrprint")
bq=("primary","boundary","check","minimal","chrprint",
 "dent")
bk=("binesc",);br=("octalesc",)
def dx(byte,mode):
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
def cb(data,mode):
 return"".join(dx(byte,mode)for byte in data).encode("ascii"
  )
def cS(mode):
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
def dv(m,mode):
 return m.group(1)
def fj(raw,mode):
 hh=mode in bq;iN=mode in bk
 lX=mode in br
 if hh:
  dist=[0]*10
 elif iN:
  dist=[0]*2
 elif lX:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;mL=0;binary_digit_count=0
 x_count=0;jw=0;nt=0;pat=cS(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dv(m,mode);d_count+=token.count(100)
   mL+=token.count(92);x_count+=token.count(120)
   if hh:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iN:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif lX:
    jw+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nt+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-mL-binary_digit_count-x_count\
  -jw-nt
 total_digit_count=decimal_digit_count+binary_digit_count+jw+nt
 return(d_count,decimal_digit_count,mL,binary_digit_count,x_count,
  jw,ent,first,nt,tuple(dist),other,total_digit_count)
def bI(data,mode,line_size,eol):
 raw=cb(data,mode)
 (d_count,decimal_digit_count,mL,binary_digit_count,x_count,
  jw,ent,first,nt,dist,other,total_digit_count)=fj(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dx(byte,mode).encode("ascii")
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
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,mL,binary_digit_count,x_count,
  jw,ent,first,n3,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nt,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dw(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bI(data,alphabet_mode,line_size,eol)
def bw(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cS(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dv(m,mode)
   if mode in eh:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bk:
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
 back=bytes(out);again,_c,_s,_l=bI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hg(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=dw(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nG,binary_digit_count,x_count,
  octal_digit_count,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,
  total_digit_count)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nG,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mf,"other_body_chars":8*
  q9,"line_crlfs":8*len(eol)*n3,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qu else 8*len(jd),
  "footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=bw(ho,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"decimal",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nG),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  i3),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mf),("digit_distribution",
  oq),("other_body_chars",q9),("body_chars",kP),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"decimal_text":text,"escape_chars":jq,
  "decimal_data":payload,"decimal_encoded":rQ}
ep=("primary","boundary","check","minimal","chrprint")
bu=("primary","boundary","check","minimal","chrprint")
a7=("descesc","dent");bm=("binesc",)
bv=("octalesc",)
def dL(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def c5(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dN(byte,mode):
 if mode=="minimal":
  return"\\t"+c5(byte)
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
  return"\\t"+dL(byte)
 return"\\t"+dL(byte)
def cm(data,mode):
 return"".join(dN(byte,mode)for byte in data).encode("ascii"
  )
def c6(mode):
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
def b5(m,mode):
 return m.group(1)
def fA(raw,mode):
 h5=mode in bu
 hh=mode in a7
 iN=mode in bm;lX=mode in bv
 if h5:
  dist=[0]*3
 elif hh:
  dist=[0]*10
 elif iN:
  dist=[0]*2
 elif lX:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;mL=0;decimal_digit_count=0
 x_count=0;jw=0;nt=0;pat=c6(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b5(m,mode)
   t_count+=token.count(116);mL+=token.count(92);x_count+=token.count(120)
   if h5:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hh:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iN:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lX:
    jw+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nt+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-mL-decimal_digit_count\
  -x_count-jw-nt
 total_digit_count=ternary_digit_count+decimal_digit_count+jw+nt
 return(t_count,ternary_digit_count,mL,decimal_digit_count,x_count
  ,jw,ent,first,nt,tuple(dist),other,total_digit_count)
def bN(data,mode,line_size,eol):
 raw=cm(data,mode)
 (t_count,ternary_digit_count,mL,decimal_digit_count,x_count,
  jw,ent,first,nt,dist,other,total_digit_count)=fA(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dN(byte,mode).encode("ascii")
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
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,mL,decimal_digit_count,x_count
  ,jw,ent,first,n3,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nt,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bN(data,alphabet_mode,line_size,eol)
def bC(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=c6(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b5(m,mode)
   if mode in ep:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bm:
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
def h4(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=dM(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nG,decimal_digit_count,x_count,
  octal_digit_count,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,
  total_digit_count)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nG,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mf,"other_body_chars":8*
  q9,"line_crlfs":8*len(eol)*n3,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qu else 8*len(jd),
  "footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=bC(ho,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"ternary",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nG),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  i3),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mf),("digit_distribution",
  oq),("other_body_chars",q9),("body_chars",kP),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"ternary_text":text,"escape_chars":jq,
  "ternary_data":payload,"ternary_encoded":rQ}
ca=("primary","boundary","check","minimal","chrprint")
a0=("primary","boundary","check","minimal",
 "chrprint")
aV=("ternesc",);aU=("descesc","dent")
aY=("binesc",);a1=("octalesc",)
def bZ(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bK(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aQ(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def b1(byte,mode):
 if mode=="minimal":
  return"\\q"+bK(byte)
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
  return"\\q"+bZ(byte)
 return"\\q"+bZ(byte)
def bA(data,mode):
 return"".join(b1(byte,mode)for byte in data).encode(
  "ascii")
def bL(mode):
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
def bp(m,mode):
 return m.group(1)
def cY(raw,mode):
 eb=mode in a0
 h5=mode in aV
 hh=mode in aU
 iN=mode in aY
 lX=mode in a1
 if eb:
  dist=[0]*4
 elif h5:
  dist=[0]*3
 elif hh:
  dist=[0]*10
 elif iN:
  dist=[0]*2
 elif lX:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;mL=0;ternary_digit_count=0
 x_count=0;jw=0;nt=0;pat=bL(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bp(m,mode)
   q_count+=token.count(113);mL+=token.count(92);x_count+=token.count(120)
   if eb:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif h5:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hh:
    for c in digits:
     dist[c-48]+=1
   elif iN:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lX:
    jw+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nt+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-mL-ternary_digit_count\
  -x_count-jw-nt
 total_digit_count=quaternary_digit_count+ternary_digit_count+jw\
  +nt
 return(q_count,quaternary_digit_count,mL,ternary_digit_count,
  x_count,jw,ent,first,nt,tuple(dist),other,
  total_digit_count)
def bj(data,mode,line_size,eol):
 raw=bA(data,mode)
 (q_count,quaternary_digit_count,mL,ternary_digit_count,x_count,
  jw,ent,first,nt,dist,other,total_digit_count)=cY(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=b1(byte,mode).encode("ascii")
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
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,mL,ternary_digit_count,
  x_count,jw,ent,first,n3,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nt,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def b0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bj(data,alphabet_mode,line_size,eol)
def a3(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bL(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bp(m,mode)
   if mode in ca:
    value=int(digits,4)
   elif mode in aV:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aY:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a1:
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
 back=bytes(out);again,_c,_s,_l=bj(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ea(seq,line_size=64,alphabet_mode="primary",hN
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=b0(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nG,ternary_digit_count,x_count,
  octal_digit_count,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,
  total_digit_count)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nG,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mf,
  "other_body_chars":8*q9,"line_crlfs":8*len(eol)*n3,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qu else 8*
  len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=a3(ho,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"quaternary",data_mode,n,8*len(jj),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nG),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  i3),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mf),("digit_distribution",
  oq),("other_body_chars",q9),("body_chars",kP),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"quaternary_text":text,"escape_chars":jq,
  "quaternary_data":payload,"quaternary_encoded":rQ}
en=("primary","boundary","check","minimal","chrprint")
bs=("primary","boundary","check","minimal","chrprint")
aW=("quatesc",);a6=("ternesc",)
a5=("descesc","dent");bl=("binesc",)
bt=("octalesc",)
def dE(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cZ(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aR(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def a4(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dG(byte,mode):
 if mode=="minimal":
  return"\\5"+cZ(byte)
 if mode=="quatesc":
  return"\\q"+aR(byte)
 if mode=="ternesc":
  return"\\t"+a4(byte)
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
  return"\\5"+dE(byte)
 return"\\5"+dE(byte)
def cj(data,mode):
 return"".join(dG(byte,mode)for byte in data).encode("ascii"
  )
def c4(mode):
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
def b2(m,mode):
 return m.group(1)
def fu(raw,mode):
 hS=mode in bs
 eb=mode in aW
 h5=mode in a6
 hh=mode in a5
 iN=mode in bl;lX=mode in bt
 if hS:
  dist=[0]*5
 elif eb:
  dist=[0]*4
 elif h5:
  dist=[0]*3
 elif hh:
  dist=[0]*10
 elif iN:
  dist=[0]*2
 elif lX:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;mL=0
 quaternary_digit_count=0;x_count=0;jw=0;nt=0
 pat=c4(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b2(m,mode)
   if hS:
    five_count+=token.count(53)
   mL+=token.count(92);x_count+=token.count(120)
   if hS:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif eb:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif h5:
    for c in digits:
     dist[c-48]+=1
   elif hh:
    for c in digits:
     dist[c-48]+=1
   elif iN:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lX:
    jw+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nt+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-mL-quaternary_digit_count\
  -x_count-jw-nt
 total_digit_count=senary_digit_count+quaternary_digit_count+jw+nt
 return(five_count,senary_digit_count,mL,quaternary_digit_count,
  x_count,jw,ent,first,nt,tuple(dist),other,
  total_digit_count)
def bM(data,mode,line_size,eol):
 raw=cj(data,mode)
 (five_count,senary_digit_count,mL,quaternary_digit_count,x_count,
  jw,ent,first,nt,dist,other,total_digit_count)=fu(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dG(byte,mode).encode("ascii")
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
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,mL,quaternary_digit_count,
  x_count,jw,ent,first,n3,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nt,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bM(data,alphabet_mode,line_size,eol)
def bB(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=c4(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b2(m,mode)
   if mode in en:
    value=int(digits,5)
   elif mode in aW:
    value=int(digits,4)
   elif mode in a6:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bl:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bt:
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
def hR(seq,line_size=64,alphabet_mode="primary",hN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=dF(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nG,quaternary_digit_count,x_count,
  octal_digit_count,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,
  total_digit_count)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nG,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mf,
  "other_body_chars":8*q9,"line_crlfs":8*len(eol)*n3,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qu else 8*
  len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=bB(ho,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"quinary",data_mode,n,8*len(jj),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nG),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",i3),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mf),("digit_distribution",oq),("other_body_chars",
  q9),("body_chars",kP),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"quinary_text":text,"escape_chars":jq,
  "quinary_data":payload,"quinary_encoded":rQ}
bG=("primary","boundary","check","minimal","chrprint")
aS=("primary","boundary","check","minimal",
 "chrprint")
ai=("icosididesc",)
aj=("icosihenesc",)
aI=("icosaesc",)
ag=("enneaesc",)
aq=("octaesc",)
ah=("heptaesc",)
ap=("hexaesc",)
ak=("pentaesc",)
al=("tetraesc",)
az=("triesc",);ax=("duoesc",)
aD=("unesc",);aO=("nonesc",)
aC=("octesc",);ay=("septesc",)
aP=("senesc",);aJ=("quinesc",)
ar=("quatesc",);aK=("ternesc",)
aH=("descesc","dent");aN=("binesc",)
aT=("octalesc",)
def bx(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLM"[v%23]);v//=23
 return"".join(reversed(out))
def bn(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJKLM"[v%23]);v//=23
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def ad(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def aE(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def an(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def ab(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def am(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def af(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def aw(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def at(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def aB(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aL(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aA(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aM(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aF(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ao(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aG(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bz(byte,mode):
 if mode=="minimal":
  return"\\g"+bn(byte)
 if mode=="icosididesc":
  return"\\v"+ac(byte)
 if mode=="icosihenesc":
  return"\\w"+ad(byte)
 if mode=="icosaesc":
  return"\\i"+aE(byte)
 if mode=="enneaesc":
  return"\\n"+aa(byte)
 if mode=="octaesc":
  return"\\o"+an(byte)
 if mode=="heptaesc":
  return"\\e"+ab(byte)
 if mode=="hexaesc":
  return"\\h"+am(byte)
 if mode=="pentaesc":
  return"\\p"+ae(byte)
 if mode=="tetraesc":
  return"\\q"+af(byte)
 if mode=="triesc":
  return"\\t"+aw(byte)
 if mode=="duoesc":
  return"\\d"+at(byte)
 if mode=="unesc":
  return"\\u"+aB(byte)
 if mode=="nonesc":
  return"\\9"+aL(byte)
 if mode=="octesc":
  return"\\8"+aA(byte)
 if mode=="septesc":
  return"\\7"+av(byte)
 if mode=="senesc":
  return"\\6"+aM(byte)
 if mode=="quinesc":
  return"\\5"+aF(byte)
 if mode=="quatesc":
  return"\\q"+ao(byte)
 if mode=="ternesc":
  return"\\t"+aG(byte)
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
  return"\\g"+bx(byte)
 return"\\g"+bx(byte)
def bh(data,mode):
 return"".join(bz(byte,mode)for byte in data).encode(
  "ascii")
def bo(mode):
 if mode=="minimal":
  return re.compile(rb"\\g(0|[1-9ABCDEFGHIJKLM][0-9ABCDEFGHIJKLM]{0,1})")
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
 return re.compile(rb"\\g([0-9ABCDEFGHIJKLM]{2})")
def a2(m,mode):
 return m.group(1)
def bX(raw,mode):
 cH=mode in aS
 df=mode in ai
 dg=mode in aj
 hw=mode in aI
 da=mode in ag
 d7=mode in aq
 dc=mode in ah
 d5=mode in ap
 dj=mode in ak
 dm=mode in al
 e9=mode in az
 eV=mode in ax
 gh=mode in aD
 jv=mode in aO
 f2=mode in aC
 e6=mode in ay
 jI=mode in aP
 hS=mode in aJ
 eb=mode in ar
 h5=mode in aK
 hh=mode in aH
 iN=mode in aN
 lX=mode in aT
 if cH:
  dist=[0]*23
 elif df:
  dist=[0]*22
 elif dg:
  dist=[0]*21
 elif hw:
  dist=[0]*20
 elif da:
  dist=[0]*19
 elif d7:
  dist=[0]*18
 elif dc:
  dist=[0]*17
 elif d5:
  dist=[0]*16
 elif dj:
  dist=[0]*15
 elif dm:
  dist=[0]*14
 elif e9:
  dist=[0]*13
 elif eV:
  dist=[0]*12
 elif gh:
  dist=[0]*11
 elif jv:
  dist=[0]*9
 elif f2:
  dist=[0]*8
 elif e6:
  dist=[0]*7
 elif jI:
  dist=[0]*6
 elif hS:
  dist=[0]*5
 elif eb:
  dist=[0]*4
 elif h5:
  dist=[0]*3
 elif hh:
  dist=[0]*10
 elif iN:
  dist=[0]*2
 elif lX:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;g_count=0;icositridary_digit_count=0;mL=0
 icosididary_digit_count=0;x_count=0;jw=0;nt=0
 pat=bo(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a2(m,mode)
   if cH:
    g_count+=token.count(103)
   mL+=token.count(92);x_count+=token.count(120)
   if cH:
    icositridary_digit_count+=len(digits)
    for c in digits:
     dist[22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif df:
    icosididary_digit_count+=len(digits)
    for c in digits:
     dist[21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dg:
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif hw:
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif da:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif d7:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dc:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif d5:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dj:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dm:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif e9:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eV:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif gh:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif jv:
    for c in digits:
     dist[c-48]+=1
   elif f2:
    for c in digits:
     dist[c-48]+=1
   elif e6:
    for c in digits:
     dist[c-48]+=1
   elif jI:
    for c in digits:
     dist[c-48]+=1
   elif hS:
    for c in digits:
     dist[c-48]+=1
   elif eb:
    for c in digits:
     dist[c-48]+=1
   elif h5:
    for c in digits:
     dist[c-48]+=1
   elif hh:
    for c in digits:
     dist[c-48]+=1
   elif iN:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lX:
    jw+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nt+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-g_count-icositridary_digit_count-mL-icosididary_digit_count\
  -x_count-jw-nt
 total_digit_count=icositridary_digit_count+icosididary_digit_count+jw\
  +nt
 return(g_count,icositridary_digit_count,mL,
  icosididary_digit_count,x_count,jw,ent,first,nt,tuple(
  dist),other,total_digit_count)
def aZ(data,mode,line_size,eol):
 raw=bh(data,mode)
 (g_count,icositridary_digit_count,mL,icosididary_digit_count,
  x_count,jw,ent,first,nt,dist,other,total_digit_count)=bX(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bz(byte,mode).encode("ascii")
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
 n3=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(g_count,icositridary_digit_count,mL,
  icosididary_digit_count,x_count,jw,ent,first,n3,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nt,dist,other,total_digit_count)
 return body,encoded_chars,stats,lines
def by(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aZ(data,alphabet_mode,line_size,eol)
def aX(body,mode,line_size,eol,nE):
 if not body:
  return b""if not nE else None
 px=[];pos=0
 for idx,ln in enumerate(nE):
  rE=body[pos:pos+ln]
  if len(rE)!=ln:
   return None
  pos+=ln;px.append(rE)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in px:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(px)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bo(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a2(m,mode)
   if mode in bG:
    value=int(digits,23)
   elif mode in ai:
    value=int(digits,22)
   elif mode in aj:
    value=int(digits,21)
   elif mode in aI:
    value=int(digits,20)
   elif mode in ag:
    value=int(digits,19)
   elif mode in aq:
    value=int(digits,18)
   elif mode in ah:
    value=int(digits,17)
   elif mode in ap:
    value=int(digits,16)
   elif mode in ak:
    value=int(digits,15)
   elif mode in al:
    value=int(digits,14)
   elif mode in az:
    value=int(digits,13)
   elif mode in ax:
    value=int(digits,12)
   elif mode in aD:
    value=int(digits,11)
   elif mode in aO:
    value=int(digits,9)
   elif mode in aC:
    value=int(digits,8)
   elif mode in ay:
    value=int(digits,7)
   elif mode in aP:
    value=int(digits,6)
   elif mode in aJ:
    value=int(digits,5)
   elif mode in ar:
    value=int(digits,4)
   elif mode in aK:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aN:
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
 back=bytes(out);again,_c,_s,_l=aZ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def cG(seq,line_size=64,alphabet_mode="primary",
 hN="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gG(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mR(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ou=(data_bits+7)//8;data_bytes=dict_bytes+ou
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ou*8-data_bits)).to_bytes(ou,"big")if ou else b""
  else:
   sym=bytes(ou)
  payload=dictionary+sym;byte_pad=ou*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jk=(f"-----begin {member_name}-----")
  jd=(f"-----end {member_name}-----")
 else:
  jk=(f"-----BEGIN {member_name}-----")
  jd=(f"-----END {member_name}-----")
 jj=jk.encode()+eol;jc=jd.encode()+eol
 rQ,kP,stats,lines=by(payload,
  alphabet_mode,line_size,eol)
 (g_count,icositridary_digit_count,nG,icosididary_digit_count,
  x_count,octal_digit_count,jq,i3,n3,ka,
  max_line_len,mean_line_len,mf,oq,q9,
  total_digit_count)=stats
 n1=len(lines)
 qu=container_mode in("no_header_footer","header_footer_excluded")
 la=b""if qu else jj
 lc=b""if qu else jc;body=rQ+(eol if lines else b"")
 text=la+body+lc
 split={"header":0 if qu else 8*len(jk),"header_crlf":0 if
  qu else 8*len(eol),"g_chars":8*g_count,"icositridary_digit_chars"
  :8*icositridary_digit_count,"backslash_chars":8*nG,
  "icosididary_digit_chars":8*icosididary_digit_count,"x_chars":8*x_count
  ,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mf
  ,"other_body_chars":8*q9,"line_crlfs":8*len(eol)*n3,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qu else 8*
  len(jd),"footer_crlf":0 if qu else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hP=data_bits;ji=total-hP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qu:
   if not raw.startswith(jj):
    ok=False
   raw=raw[len(jj):]
   if not raw.endswith(jc):
    ok=False
   raw=raw[:len(raw)-len(jc)]if jc else raw
  ho=raw
  if ho!=body:
   ok=False
  hO=aX(ho,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hO is None:
   ok=False;hO=b""
  kY=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hO)!=kY:
   ok=False
  if alphabet_mode=="check":
   if len(hO)<4:
    ok=False;hO=b""
   else:
    body,chk=(hO[:-4],hO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hO=body
  if hO!=payload:
   ok=False
  if len(hO)!=data_bytes:
   ok=False
  fork=hO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kO=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kO+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kO))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ji/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ji\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n6=((0,n,"icosididary",data_mode,n,8*len(jj),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jk,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n1,len(jj),kP,n3,byte_pad,len
  (text),kP,n1,jq,len(jc),len(
  jc),len(text),line_size,data_mode,len(jj),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jk.encode()),tuple(jd.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jj)),("data_bytes",data_bytes),("lines",
  n1),("encoded_chars",kP),("line_breaks",n3),(
  "escape_count",jq),("text_bytes",len(text)),("g_count",g_count
  ),("icositridary_digit_count",icositridary_digit_count),(
  "backslase_count",nG),("icosididary_digit_count",
  icosididary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",i3),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mf),("digit_distribution",oq),("other_body_chars",
  q9),("body_chars",kP),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":ji,"preamble":ji,
  "payload":hP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n6,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ji,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n3,"archive_pad_bytes":n3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n1,kP,n3,kP),
  "trailer_hex":(tuple(jc),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jj),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jj),"main_block":len
  (jj),"file_block":len(jj),"archive_block_bytes":len(
  jj)+len(jc),"dir_offset":len(jj),
  "dir_length":n1,"offsets":(len(jj),),"header_bytes":
  jj,"icositridary_text":text,"escape_chars":jq,
  "icositridary_data":payload,"icositridary_encoded":rQ}
def bE(ids):
 key=tuple(ids)
 if key in em:
  return em[key]
 result=au(list(ids));em[key]=result
 return result
def au(ids):
 freq=je(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dk(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cG(ids)
 cE=float(cG(ids,alphabet_mode=
  "icosididesc")["total"])
 cF=float(cG(ids,alphabet_mode=
  "icosihenesc")["total"])
 fU=float(cG(ids,alphabet_mode="icosaesc")[
  "total"])
 cw=float(cG(ids,alphabet_mode="enneaesc")[
  "total"])
 di=float(cG(ids,alphabet_mode="octaesc")[
  "total"])
 cD=float(cG(ids,alphabet_mode="heptaesc")[
  "total"])
 dd=float(cG(ids,alphabet_mode="hexaesc")[
  "total"])
 cJ=float(cG(ids,alphabet_mode="pentaesc")[
  "total"])
 cL=float(cG(ids,alphabet_mode="tetraesc")[
  "total"])
 ed=float(cG(ids,alphabet_mode="triesc")[
  "total"])
 dW=float(cG(ids,alphabet_mode="duoesc")[
  "total"])
 fd=float(cG(ids,alphabet_mode="unesc")[
  "total"])
 hJ=float(cG(ids,alphabet_mode="nonesc")["total"
  ])
 e0=float(cG(ids,alphabet_mode="octesc")[
  "total"])
 ec=float(cG(ids,alphabet_mode="septesc")[
  "total"])
 hU=float(cG(ids,alphabet_mode="senesc")["total"
  ])
 f5=float(hR(ids)["total"])
 dl=float(ea(ids)["total"])
 gd=float(h4(ids)["total"])
 fF=float(hg(ids)["total"])
 g4=float(iM(ids)["total"])
 nu=float(pW(ids)["total"]);jx=float(lW(ids)["total"])
 jN=float(ma(ids)["total"])
 jB=float(l5(ids)["total"]);p2=float(r5(ids)["total"])
 m3=float(pB(ids)["total"]);lq=float(ns(ids)["total"])
 mj=float(oB(ids)["total"]);mo=float(oD(ids)["total"])
 l3=float(n9(ids)["total"]);n5=float(qG(ids)["total"])
 qK=float(sB(ids)["total"]);g1=float(iJ(ids)["total"])
 oJ=float(rl(ids)["total"])
 gW=float(iE(ids)["total"])
 gY=float(iG(ids)["total"])
 gX=float(iF(ids)["total"])
 g0=float(iI(ids)["total"])
 gU=float(iC(ids)["total"])
 gV=float(iD(ids)["total"])
 gZ=float(iH(ids)["total"])
 ms=float(oI(ids)["total"]);oH=float(rj(ids)["total"])
 oE=float(rg(ids)["total"]);nx=float(pY(ids)["total"])
 nw=float(pX(ids)["total"]);nq=float(pU(ids)["total"])
 oF=float(rh(ids)["total"]);n4=float(qF(ids)["total"])
 oO=float(rn(ids)["total"]);mJ=float(pl(ids)["total"])
 nD=float(p8(ids)["total"]);mK=float(pm(ids)["total"])
 mQ=float(pt(ids)["total"]);od=float(qL(ids)["total"])
 pk=float(rw(ids)["total"]);kN=float(m0(ids)["total"])
 ox=float(q8(ids)["total"])
 hV=float(jL(ids)["total"])
 oM=float(rm(ids)["total"]);mt=float(oN(ids)["total"])
 le=float(nr(ids)["total"]);rk=float(s8(ids)["total"])
 iS=float(kA(ids)["total"]);nS=float(ql(ids)["total"])
 eN=float(fB(ids,0.5)[0])if n else 0.0
 jt=float(lG(ids)["total"])
 lH=float(nQ(ids)["total"]);lE=float(nN(ids)["total"])
 nM=float(qh(ids)["total"]);lF=float(nO(ids)["total"])
 nP=float(qj(ids)["total"])
 hY=float(jQ(ids)["total"])
 nL=float(qe(ids)["total"]);mv=float(oP(ids)["total"])
 g6=float(iR(ids)["total"])
 fG=float(hj(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rO=kS(ids)
 pm_c=sv(ids);gol=jg(ids);rans_c=oc(ids);tans_c=ow(ids)
 nC,_,_=hv(freq)
 lr=float(sum(f*nC[x]for x,f in freq.items()))
 ga=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 r6=n*h_bits;_,qg=sb(ids);bwt=pr(ids);ppm=qI(ids)
 ctw=pC(ids);rep=e4(ids);dmc=pI(ids)
 lI=float(nR(ids)["total"])
 hL=[("icositridary",b_lz),("icosididary",cE),(
  "icosihenary",cF),("icosary",fU),(
  "enneadecary",cw),("octodecary",di),(
  "heptadecary",cD),("hexadecary",dd),(
  "pentadecary",cJ),("tetradecary",cL),(
  "tridecary",ed),("duodecary",dW),("undecary",
  fd),("nonary",hJ),("octonary",e0),(
  "septenary",ec),("senary",hU),("quinary",
  f5),("quaternary",dl),("ternary",gd
  ),("decimal",fF),("binary",g4),("hex",nu),(
  "octal",jx),("shell",jN),("regex",jB),("js",
  p2),("css",m3),("hent",lq),("uesc",mj),(
  "utf7",mo),("puny",l3),("pct",n5),("qp",qK
  ),("base91",g1),("z85",oJ),("base45",gW),(
  "base62",gY),("base58",gX),("base85",g0),
  ("base16",gU),("base32",gV),("base64",gZ)
  ,("yenc",ms),("xxe",oH),("uue",oE),("hqx",
  nx),("hog",nw),("grp",nq),("wad",oF),("pak"
  ,n4),("zoo",oO),("arc",mJ),("lha",nD),(
  "arj",mK),("cab",mQ),("rar",od),("ar",pk),(
  "cpio",kN),("tar",ox),("7z",hV),("zip",
  oM),("zlib",mt),("gzip",le),("xz",rk),(
  "bzip2",iS),("lzx",nS),("lznt1",jt),("lzrw",
  lH),("lzjb",lE),("lzf",nM),("lzma",lF),(
  "lzo",nP),("snappy",hY),("lz4",nL),("zstd",
  mv),("brotli",g6),("deflate",fG),("lzss",
  lI),("lzw",float(qk(ids)["total"])),("lz77",lI),(
  "adaptive_huffman",float(fC(ids))),("elias_delta",float(
  rO["totals"]["delta"])),("elias_gamma",float(rO["totals"][
  "gamma"])),("elias_omega",float(rO["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",lr),("shannon_length",ga),("fixed_length",
  float(n*mR(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",r6),("arithmetic_terminated",r6+2 if n
  else 0.0),("adaptive_arithmetic",eN),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",qg)]
 iV=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hL)
 elems=core["elements"];counts=core["counts"];nI=counts.get("literal",0)
 rep_n=0;kZ=0;sU=nI;hD=core["archive_blocks"]
 fb=core["extra_n"];rB=core["chunks"]
 def ot(vals):
  return(r12(sj(vals)),r12(nX(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sx(vals)))
 def m7(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kI(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qa=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 r8=sorted(qa,key=lambda r:(-r[1],repr(r[0])))[:10]
 lA=sorted(qa,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mR(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mc=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "g_chars",split["g_chars"]),("icositridary_digit_chars",split[
  "icositridary_digit_chars"]),("backslash_chars",split["backslash_chars"
  ]),("icosididary_digit_chars",split["icosididary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 sN=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];iT=[e[6]for e in elems]
 f4=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-r6),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),sU,nI,rep_n,kZ,rB,
  hD,fb,n,r12(ratio(sU,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kZ,sU)),ot(ml_vals),ot(of_vals)
  ,ot(iT),m7(ml_vals),m7(of_vals),m7
  (core["rep_slots"]),m7([e[2]for e in elems]),mc,(core[
  "wlit"],core["chunk_size"],core["window"]),(rB,hD,
  fb),(sU,rB,n),tuple(r8),tuple(lA),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sN,kI((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kI((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rB,rB),("header_block",hD,rB),(
  "extra_block",fb,rB),("token",sU,sU),(
  "literal",nI,sU),("rep_match",rep_n,sU),(
  "explicit_match",kZ,sU),("match",rep_n+kZ,sU)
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
 jT=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jz,prev=[],None
 for k in ks:
  pc=cG(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rK=(0.0,)*6
  else:
   rK=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jz.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rK);prev=vals
 b9=(f4,iV,jT,tuple(
  jz))
 primary=per_token
 def jU(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cG(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kB(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 h6=[jU("line_76",line_size=76),jU("line_72",
  line_size=72),jU("no_wrapping",line_size=0),jU(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jU
  ("minimal_icositridary",alphabet_mode="minimal"),jU(
  "icosididary_escape",alphabet_mode="icosididesc"),jU(
  "icosihenary_escape",alphabet_mode="icosihenesc"),jU(
  "icosary_escape",alphabet_mode="icosaesc"),jU(
  "enneadecary_escape",alphabet_mode="enneaesc"),jU(
  "octodecary_escape",alphabet_mode="octaesc"),jU(
  "heptadecary_escape",alphabet_mode="heptaesc"),jU(
  "hexadecary_escape",alphabet_mode="hexaesc"),jU(
  "pentadecary_escape",alphabet_mode="pentaesc"),jU(
  "tetradecary_escape",alphabet_mode="tetraesc"),jU(
  "tridecary_escape",alphabet_mode="triesc"),jU(
  "duodecary_escape",alphabet_mode="duoesc"),jU(
  "undecary_escape",alphabet_mode="unesc"),jU("nonary_escape",
  alphabet_mode="nonesc"),jU("octonary_escape",alphabet_mode=
  "octesc"),jU("septenary_escape",alphabet_mode="septesc"),
  jU("senary_escape",alphabet_mode="senesc"),jU(
  "quinary_escape",alphabet_mode="quinesc"),jU(
  "quaternary_escape",alphabet_mode="quatesc"),jU(
  "ternary_escape",alphabet_mode="ternesc"),jU("decimal_escape",
  alphabet_mode="descesc"),jU("decimal_entity",alphabet_mode=
  "dent"),jU("binary_escape",alphabet_mode="binesc"),jU
  ("hex_escape",alphabet_mode="hexesc"),jU("octal_escape",
  alphabet_mode="octalesc"),jU("shell_escape",alphabet_mode=
  "shellesc"),jU("regex_escape",alphabet_mode="regexesc"),
  jU("js_escape",alphabet_mode="jsesc"),jU("css_escape"
  ,alphabet_mode="cssesc"),jU("html_entity",alphabet_mode="hent"
  ),jU("chr_printable",alphabet_mode="chrprint"),jU(
  "checksum_double_sha256",alphabet_mode="check"),jU("lf",
  line_mode="lf"),jU("longer_label",label_mode="longer"),
  jU("no_header_footer",container_mode="no_header_footer"),
  jU("header_footer_excluded",container_mode=
  "header_footer_excluded"),jU("crlfs_excluded",container_mode=
  "crlfs_excluded"),jU("container_excluded",container_mode=
  "data_only"),jU("data_8bit",data_mode="byte8"),jU(
  "data_utf8_newline",data_mode="utf8"),jU("data_dictionary",
  data_mode="dictionary"),jU("reversed",list(reversed(ids))),
  jU("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jU("hapax_removed",[x for x in ids if x not in hapax]),
  jU("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  h6.append(jU(f"cap_{cap_k}_overflow",kB(
   cap_k)))
 half=n//2
 sq=[jU("first_half",ids[:half]),jU("second_half",
  ids[half:]),jU("even_positions",ids[1::2]),jU(
  "odd_positions",ids[0::2])]
 if hapax:
  na=gG(hapax)[0];pJ=[x for x in ids if x!=na]
 else:
  pJ=list(ids)
 rM=[]
 for x in ids:
  rM.append(x)
  if x in hapax:
   rM.append(x)
 jJ=[jU("drop_one_hapax_type",pJ),jU(
  "duplicate_hapax",rM)]
 variants=(tuple(h6),tuple(sq),tuple(jJ))
 sgt=sP(freq)if n else{"h":0.0,"p0":0.0}
 q1=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=l7(freq)[0];katz_h=hx(freq)[0];jm_h=kV(jm_qs(freqs))
 kn_h,mkn_h,_=lx(freq);wb_h,oG,_=mq(freq)
 rS,qT,sd_b=dR(ids);huff_l=ratio(lr,n)
 on=ratio(ga,n);rV=float(mR(v))if v>1 else 0.0
 ix=(fB(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qg,n)
 lz_c=len(lD(ids)["phrases"]);sd=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sy=ratio(sum(ppm["escape_counts"].values()),n)
 rS=[("icositridary",ratio(b_lz,n)*ln2),("icosididary",ratio(
  cE,n)*ln2),("icosihenary",ratio(cF,n)*ln2
  ),("icosary",ratio(fU,n)*ln2),("enneadecary",ratio(
  cw,n)*ln2),("octodecary",ratio(di,n)*ln2),
  ("heptadecary",ratio(cD,n)*ln2),("hexadecary",ratio(
  dd,n)*ln2),("pentadecary",ratio(cJ,n)*ln2)
  ,("tetradecary",ratio(cL,n)*ln2),("tridecary",ratio(
  ed,n)*ln2),("duodecary",ratio(dW,n)*ln2),(
  "undecary",ratio(fd,n)*ln2),("nonary",ratio(hJ,n)
  *ln2),("octonary",ratio(e0,n)*ln2),("septenary",ratio(
  ec,n)*ln2),("senary",ratio(hU,n)*ln2),("quinary"
  ,ratio(f5,n)*ln2),("quaternary",ratio(dl,n)*
  ln2),("ternary",ratio(gd,n)*ln2),("decimal",ratio(
  fF,n)*ln2),("binary",ratio(g4,n)*ln2),("hex",ratio
  (nu,n)*ln2),("octal",ratio(jx,n)*ln2),("shell",ratio(
  jN,n)*ln2),("regex",ratio(jB,n)*ln2),("js",ratio(
  p2,n)*ln2),("css",ratio(m3,n)*ln2),("hent",ratio(
  lq,n)*ln2),("uesc",ratio(mj,n)*ln2),("utf7",ratio(
  mo,n)*ln2),("puny",ratio(l3,n)*ln2),("pct",ratio(
  n5,n)*ln2),("qp",ratio(qK,n)*ln2),("base91",ratio(
  g1,n)*ln2),("z85",ratio(oJ,n)*ln2),("base45",ratio(
  gW,n)*ln2),("base62",ratio(gY,n)*ln2),("base58",
  ratio(gX,n)*ln2),("base85",ratio(g0,n)*ln2),(
  "base16",ratio(gU,n)*ln2),("base32",ratio(gV,n)*ln2
  ),("base64",ratio(gZ,n)*ln2),("yenc",ratio(ms,n)*ln2)
  ,("xxe",ratio(oH,n)*ln2),("uue",ratio(oE,n)*ln2),("hqx",
  ratio(nx,n)*ln2),("hog",ratio(nw,n)*ln2),("grp",ratio(
  nq,n)*ln2),("wad",ratio(oF,n)*ln2),("pak",ratio(n4
  ,n)*ln2),("zoo",ratio(oO,n)*ln2),("arc",ratio(mJ,n)*ln2),
  ("lha",ratio(nD,n)*ln2),("arj",ratio(mK,n)*ln2),("cab",
  ratio(mQ,n)*ln2),("rar",ratio(od,n)*ln2),("ar",ratio(
  pk,n)*ln2),("cpio",ratio(kN,n)*ln2),("tar",ratio(
  ox,n)*ln2),("7z",ratio(hV,n)*ln2),("zip",ratio(
  oM,n)*ln2),("zlib",ratio(mt,n)*ln2),("gzip",ratio(
  le,n)*ln2),("xz",ratio(rk,n)*ln2),("bzip2",ratio(
  iS,n)*ln2),("lzx",ratio(nS,n)*ln2),("lznt1",ratio(
  jt,n)*ln2),("lzrw",ratio(lH,n)*ln2),("lzjb",ratio(
  lE,n)*ln2),("lzf",ratio(nM,n)*ln2),("lzma",ratio(
  lF,n)*ln2),("lzo",ratio(nP,n)*ln2),("snappy",ratio(
  hY,n)*ln2),("lz4",ratio(nL,n)*ln2),("zstd",ratio(
  mv,n)*ln2),("brotli",ratio(g6,n)*ln2),("deflate",
  ratio(fG,n)*ln2),("lzss",ratio(lI,n)*ln2),("lzw",
  ratio(qk(ids)["total"],n)*ln2),("lz77",ratio(lI,n)*ln2),(
  "adaptive_huffman",ratio(fC(ids),n)*ln2),("elias_delta",
  ratio(rO["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rO[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rO["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sy),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sd),(
  "huffman",huff_l*ln2),("shannon_length",on*ln2),("fixed_length",
  rV*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(r6+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  ix*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",q1),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  oG),("perks",hk(freqs,ratio(1,v))[0]),("laplace",
  hk(freqs,1.0)[0]),("jeffreys",hk(freqs,0.5)[0]),(
  "wolpert_wolf",hk(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",so(freqs)["primary"])]+rS
 l4={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sO=sd_b/ln2;entropy_comp=[]
 for label,val in rS:
  val_b=val if label in l4 else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sO)),r12(ratio(val_b-per_token,sO))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qT]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pD=m4=rH=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pD+=ratio(count,v)
  m4+=ratio(k*count,n)
  no=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rH+=no
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qf=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qf
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pD),r12(m4),r12(no),r12(rH),r12(qf),r12
   (cum_lz),r12(sj([occ_lengths[i]for i in idx])),r12(sj([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rH+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sj([occ_lengths[i
  ]for i in gt_idx])),r12(sj([first_pos[x]for x in gt]))))
 mZ=(h_bits,per_token)
 hl=gG(x for x,f in freq.items()if f>=3);per_id=[]
 sD,sC={},{}
 for ident in hl:
  f=freq[ident];p=ratio(f,n);ol= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sr=list(ids);sr.remove(ident)
  rc=[x for x in ids if x!=ident]
  def leave(seq):
   qZ=je(seq)
   hb=(dk(qZ)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cG(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,mZ):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qz=leave(sr);typ,rb=leave(rc)
  sD[ident]=rb[1]-mZ[1];sC[ident]=qz[1]-mZ[1]
  kt=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(ol),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kt),r12(ratio(kt,b_lz)))+occ+typ)
 if hl:
  mM=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rx=[gG(x for x in hl if test(sD[x]))for
   test in mM]
  ne=sorted(hl,key=lambda x:(-freq[x],repr(x)))
  pK=sorted(hl,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sD[x]),r12(sC[x])
    )
  eligible=(len(hl),stats4([sD[x]for x in hl]),
   stats4([sC[x]for x in hl]),[(len(bd),bd)for bd in
   rx],[entry(x)for x in ne[:10]],[entry(x)for x in pK[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nX(vals)),r12(sx(vals))]
  bands={"above_mean":gG(x for x,f in freq.items()if f*v>n),
   "at_mean":gG(x for x,f in freq.items()if f*v==n),
   "below_mean":gG(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"icositridary":b9,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mh(ids):
 freq=je(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def m8():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def iZ():
 out=[]
 for text in m8():
  out+=re.findall(r"analyze_results identifier-icositridary-escape",text,
   flags=re.IGNORECASE)
 return out
def dV():
 return sum(len(re.findall(r"identifier-icositridary-escape",t,flags=re.
  IGNORECASE))for t in m8())
def test_analyze_results_identifier_icositridary_escape_total():
 ids=cI();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_icositridary_escape_maximum():
 ids=cI()
 assert max(je(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gT(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_icositridary_escape_minimum():
 ids=cI()
 assert min(je(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gT(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_icositridary_escape_plugin():
 sA=bE(cI())
 assert sA["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_icositridary_escape_primary():
 sA=bE(cI())
 assert sA["icositridary"]==EXPECTED_ICOSITRIDARY
 assert sA["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_ICOSITRIDARY[0]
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
  "icositridary_digit_chars","backslash_chars","icosididary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==23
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_ICOSITRIDARY[1])==102
 assert EXPECTED_ICOSITRIDARY[1][0][0]=="icositridary"
 assert EXPECTED_ICOSITRIDARY[1][1][0]=="icosididary"
 assert EXPECTED_ICOSITRIDARY[1][2][0]=="icosihenary"
 assert EXPECTED_ICOSITRIDARY[1][3][0]=="icosary"
 assert EXPECTED_ICOSITRIDARY[1][4][0]=="enneadecary"
 assert EXPECTED_ICOSITRIDARY[1][5][0]=="octodecary"
 assert EXPECTED_ICOSITRIDARY[1][6][0]=="heptadecary"
 assert EXPECTED_ICOSITRIDARY[1][7][0]=="hexadecary"
 assert EXPECTED_ICOSITRIDARY[1][8][0]=="pentadecary"
 assert EXPECTED_ICOSITRIDARY[1][9][0]=="tetradecary"
 assert EXPECTED_ICOSITRIDARY[1][10][0]=="tridecary"
 assert EXPECTED_ICOSITRIDARY[1][11][0]=="duodecary"
 assert EXPECTED_ICOSITRIDARY[1][12][0]=="undecary"
 assert EXPECTED_ICOSITRIDARY[1][13][0]=="nonary"
 assert EXPECTED_ICOSITRIDARY[1][14][0]=="octonary"
 assert EXPECTED_ICOSITRIDARY[1][15][0]=="septenary"
 assert EXPECTED_ICOSITRIDARY[1][16][0]=="senary"
 assert EXPECTED_ICOSITRIDARY[1][17][0]=="quinary"
 assert EXPECTED_ICOSITRIDARY[1][18][0]=="quaternary"
 assert EXPECTED_ICOSITRIDARY[1][19][0]=="ternary"
 assert EXPECTED_ICOSITRIDARY[1][20][0]=="decimal"
 assert EXPECTED_ICOSITRIDARY[1][21][0]=="binary"
 assert EXPECTED_ICOSITRIDARY[1][22][0]=="hex"
 assert EXPECTED_ICOSITRIDARY[1][23][0]=="octal"
 assert EXPECTED_ICOSITRIDARY[1][24][0]=="shell"
 assert EXPECTED_ICOSITRIDARY[1][25][0]=="regex"
 assert EXPECTED_ICOSITRIDARY[1][26][0]=="js"
 assert EXPECTED_ICOSITRIDARY[1][27][0]=="css"
 assert EXPECTED_ICOSITRIDARY[1][28][0]=="hent"
 assert EXPECTED_ICOSITRIDARY[1][29][0]=="uesc"
 assert EXPECTED_ICOSITRIDARY[1][30][0]=="utf7"
 assert EXPECTED_ICOSITRIDARY[1][31][0]=="puny"
 assert EXPECTED_ICOSITRIDARY[1][32][0]=="pct"
 assert EXPECTED_ICOSITRIDARY[1][33][0]=="qp"
 assert EXPECTED_ICOSITRIDARY[1][34][0]=="base91"
 assert EXPECTED_ICOSITRIDARY[1][35][0]=="z85"
 assert EXPECTED_ICOSITRIDARY[1][36][0]=="base45"
 assert EXPECTED_ICOSITRIDARY[1][37][0]=="base62"
 assert EXPECTED_ICOSITRIDARY[1][38][0]=="base58"
 assert EXPECTED_ICOSITRIDARY[1][39][0]=="base85"
 assert EXPECTED_ICOSITRIDARY[1][40][0]=="base16"
 assert EXPECTED_ICOSITRIDARY[1][41][0]=="base32"
 assert EXPECTED_ICOSITRIDARY[1][42][0]=="base64"
 assert EXPECTED_ICOSITRIDARY[1][43][0]=="yenc"
 assert EXPECTED_ICOSITRIDARY[1][44][0]=="xxe"
 assert EXPECTED_ICOSITRIDARY[1][45][0]=="uue"
 assert EXPECTED_ICOSITRIDARY[1][46][0]=="hqx"
 assert EXPECTED_ICOSITRIDARY[1][47][0]=="hog"
 assert EXPECTED_ICOSITRIDARY[1][48][0]=="grp"
 assert EXPECTED_ICOSITRIDARY[1][49][0]=="wad"
 assert EXPECTED_ICOSITRIDARY[1][50][0]=="pak"
 assert EXPECTED_ICOSITRIDARY[1][51][0]=="zoo"
 assert EXPECTED_ICOSITRIDARY[1][52][0]=="arc"
 assert EXPECTED_ICOSITRIDARY[1][53][0]=="lha"
 assert EXPECTED_ICOSITRIDARY[1][54][0]=="arj"
 assert EXPECTED_ICOSITRIDARY[1][55][0]=="cab"
 assert EXPECTED_ICOSITRIDARY[1][56][0]=="rar"
 assert EXPECTED_ICOSITRIDARY[1][57][0]=="ar"
 assert EXPECTED_ICOSITRIDARY[1][58][0]=="cpio"
 assert EXPECTED_ICOSITRIDARY[1][59][0]=="tar"
 assert EXPECTED_ICOSITRIDARY[1][60][0]=="7z"
 assert EXPECTED_ICOSITRIDARY[1][61][0]=="zip"
 assert EXPECTED_ICOSITRIDARY[1][62][0]=="zlib"
 assert EXPECTED_ICOSITRIDARY[1][63][0]=="gzip";assert prim[42][22][7][0]=="g_count"
 assert prim[42][22][8][0]=="icositridary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="icosididary_digit_count"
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
 assert EXPECTED_ICOSITRIDARY[1][64][0]=="xz"
 for row in EXPECTED_ICOSITRIDARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_ICOSITRIDARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_icositridary_escape_prefix():
 rows=EXPECTED_ICOSITRIDARY[3];prim=EXPECTED_ICOSITRIDARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_icositridary_escape_variants():
 sA=bE(cI())
 assert sA["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==52
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_icositridary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icositridary_escape_comp():
 sA=bE(cI())
 assert sA["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==135
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["icositridary",
  "icosididary","icosihenary","icosary","enneadecary","octodecary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sA["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sA["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_icositridary_escape_spectrum():
 sA=bE(cI())
 assert sA["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_icositridary_escape_eligible():
 sA=bE(cI())
 assert sA["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_icositridary_escape_elig_ids():
 po=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);po+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(po)==EXPECTED_ELIGIBLE[0]
 assert len(set(po))==len(po);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(po);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icositridary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pq=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pq==sorted(pq)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_icositridary_escape_summary():
 sA=bE(cI())
 assert sA["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_icositridary_escape_bands():
 sA=bE(cI())
 assert sA["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_icositridary_escape_top_shares():
 ids=cI();assert mh(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_icositridary_escape_top10():
 freq=je(cI())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_icositridary_escape_bottom10():
 freq=je(cI())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_icositridary_escape_dist():
 freq=je(cI())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_icositridary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rL(1)+gamma)<1e-9
 assert abs(ra(1)-math.pi**2/6)<1e-9;assert eX(5)=="00101"
 assert eT(5)=="01101";assert e1(4)=="101000"
 assert bW(1)==[0];assert bW(2)==[1]
 assert bW(3)==[0,0];assert bW(4)==[1,0]
 assert dO(0)==8
 assert by(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0
  ,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0
  ),[])
 assert by(b"\x00","primary",64,b"\r\n")[0]==b"\\g00"
 assert by(b"Hello","primary",64,b"\r\n")[0]==b"\\g33\\g49\\g4G"b"\\g4G\\g4J"
 assert by(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert by(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\g0\\g1\\gA\\gB2"
 assert by(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert aX(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aX(b"\\vBE\r\n","icosididesc",64,b"\r\n",[
  4])is None
 assert by(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert aX(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aX(b"\\wC4\r\n","icosihenesc",64,b"\r\n",[
  4])is None
 assert by(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert aX(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert aX(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert by(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert aX(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert aX(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert by(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert aX(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aX(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert by(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert aX(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert aX(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert by(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert aX(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aX(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert by(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert aX(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aX(b"\\p121\r\n","pentaesc",64,b"\r\n",[5]
  )is None
 assert by(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert aX(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aX(b"\\q144\r\n","tetraesc",64,b"\r\n",[5]
  )is None
 assert by(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aX(b"\\t000\\t168\r\n","triesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aX(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert by(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert by(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert by(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert by(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert by(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert by(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert by(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\g40\\g00"
 assert aX(b"\\g00\r\n","primary",64,b"\r\n",[4])\
  ==b"\x00"
 assert aX(b"\\g33\\g49\r\n","primary",64,b"\r\n",
  [8])==b"He"
 assert aX(b"\\gB2\r\n","primary",64,b"\r\n",[4])\
  ==b"\xff"
 assert aX(b"\\g0a\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0b\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0c\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0d\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0e\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0f\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0g\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0h\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0i\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0j\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0k\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0l\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0m\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\gB3\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\gMM\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\g0N\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert aX(b"g00\r\n","primary",64,b"\r\n",[3])is None
 assert aX(b"\\g0\r\n","primary",64,b"\r\n",[3])is None
 assert aX(b"\\g0\\g1\\gA\\gB2\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert aX(b"\\g00\r\n","minimal",64,b"\r\n",[4])is None
 assert aX(b"\\d000\\d193\r\n","duoesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aX(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert aX(b"\\u000\\u212\r\n","unesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aX(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aX(b"\\9000\\9313\r\n","nonesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aX(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aX(b"\\8000\\8377\r\n","octesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aX(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aX(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aX(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aX(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aX(b"\\t100111\r\n","ternesc",64,b"\r\n",[
  8])is None
 assert by(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aX(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert by(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aX(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aX(b"Hi&<>$'\\g40\\g00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert aX(b"\\g00 \r\n","primary",64,b"\r\n",[5])is None
 assert aX(b"\\g00\t\r\n","primary",64,b"\r\n",[5]
  )is None
 assert aX(b"\xff\\n00\r\n","primary",64,b"\r\n",[
  5])is None
 mS=by(b"foob","check",64,b"\r\n")
 qM=aX(mS[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in mS[3]])
 assert qM[:4]==b"foob";assert len(qM)==8
 single=cG(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icositridary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icositridary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("g_count",single["data_bytes"])
 assert single["fields"][8]==("icositridary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("icosididary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cG(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cG(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qc=cG([f"x{i}"for i in range(70)]);assert qc["chunks"]==1
 assert qc["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"icosididesc"},{"alphabet_mode":"icosihenesc"},{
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
  assert cG(seq,**kw)["decode_ok"]is True,kw
 assert hR(seq)["decode_ok"]is True
 assert ea(seq)["decode_ok"]is True
 assert h4(seq)["decode_ok"]is True
 assert ma(seq)["decode_ok"]is True
 assert l5(seq)["decode_ok"]is True;assert r5(seq)["decode_ok"]is True
 assert pB(seq)["decode_ok"]is True;assert ns(seq)["decode_ok"]is True
 assert n9(seq)["decode_ok"]is True;assert qG(seq)["decode_ok"]is True
 assert iJ(seq)["decode_ok"]is True;assert rl(seq)["decode_ok"]is True
 assert iE(seq)["decode_ok"]is True
 assert iE(seq)["decode_ok"]is True
 assert iG(seq)["decode_ok"]is True;assert rh(seq)["decode_ok"]is True
 assert qF(seq)["decode_ok"]is True;assert pl(seq)["decode_ok"]is True
 assert pm(seq)["decode_ok"]is True;assert pt(seq)["decode_ok"]is True
 assert qL(seq)["decode_ok"]is True;assert rw(seq)["decode_ok"]is True
 assert m0(seq)["decode_ok"]is True
 assert jL(seq)["decode_ok"]is True;assert rm(seq)["decode_ok"]is True
 assert oN(seq)["decode_ok"]is True;assert nr(seq)["decode_ok"]is True
 assert s8(seq)["decode_ok"]is True;assert kA(seq)["decode_ok"]is True
 assert ql(seq)["decode_ok"]is True;assert lG(seq)["decode_ok"]is True
 assert nN(seq)["decode_ok"]is True;assert qh(seq)["decode_ok"]is True
 assert nO(seq)["decode_ok"]is True;assert qj(seq)["decode_ok"]is True
 assert jQ(seq)["decode_ok"]is True;assert qe(seq)["decode_ok"]is True
 assert oP(seq)["decode_ok"]is True
 assert iR(seq)["decode_ok"]is True
 assert hj(seq)["decode_ok"]is True
 assert nR(seq)["decode_ok"]is True;assert rv(seq)["decode_ok"]is True
 assert fC(seq)==rv(seq)["total"];empty=bE([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["icositridary"][3]==()
 qP=bE(["a"]*20);assert qP["eligible"][0]==1
 assert qP["plugin"][0]==0.0;assert qP["primary"]>0.0
 nY=["a","b","a","c","a","b"];mixed=bE(nY)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sv(seq)["decode_ok"]is True
 assert jg(seq)["decode_ok"]is True
 assert ow(seq)["decode_ok"]is True;assert oc(seq)["decode_ok"]is True
 assert kS(seq)["decode_ok"]is True;assert qk(seq)["decode_ok"]is True
def test_analyze_results_identifier_icositridary_escape_first_last():
 ids=cI();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert iZ()==EXPECTED_DOC_ANCHORS
 assert dV()==EXPECTED_DOC_OCCURRENCES
