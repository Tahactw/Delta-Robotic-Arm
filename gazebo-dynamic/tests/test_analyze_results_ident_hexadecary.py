"""Static parity contract (#9014): scripts/analyze_results.py identifier-hexadecary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_hexadecary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_hexadecary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HEXADECARY,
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
def ck():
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
def iM(ids):
 return Counter(ids)
def gr(ids,target):
 return sorted(x for x,f in iM(ids).items()if f==target)
def nu(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def rP(vals):
 return sum(vals)/len(vals)if vals else 0.0
def r1(vals):
 if not vals:
  return 0.0
 mu=rP(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(rP(vals)),r12(nu(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def cQ(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def ri(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def qI(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def rU(freqs,n=None,v=None,js=None,ng=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if ng is None:
  ng=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,ng):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=ri(big_a+1)-sum(((f+a)/big_a)*ri(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);rL=rows[0]if rows else None
 for r in rows:
  if rL is None or r["w"]>rL["w"]:
   rL=r
 return{"rows":rows,"primary":primary,"map":rL,"n":n,"v":v}
hE=0.5772156649015328606
def cL(k):
 pt=sum(1/j for j in range(1,k));psi_k= -hE+pt
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 py=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*py
def cN(freq):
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
def dq(ids):
 freq=iM(ids);n,v=len(ids),len(freq)
 kp=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jb=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kp],[(label,0.0)for label in
   jb],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=cQ(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 rY=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+cL(f))for f in freq.
  values())
 o3=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=o3*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  pK=0.0
  for ident,f in freq.items():
   sb=dict(freq);sb[ident]-=1;pK+=(f/n)*cQ(sb)
  m6=n*h-(n-1)*pK
 else:
  m6=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 rq=[("miller_madow",h+corr),("panzeri_treves",rY),(
  "grassberger",grassberger),("hausser_strimmer",cN(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",m6)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 si=sum(1 for f in freq.values()if f>10)
 rf=sum(1 for f in freq.values()if 2<=f<=10)
 j6=(si+rf/theta if theta>0 else float(v))
 if o3>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/o3*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/o3+v1/o3*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 iP=(v/o3 if o3>0 else float(v))
 qr=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",j6),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  iP),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return rq,qr,sd_b
def gR(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=ri(big_a+1)-sum(((f+beta)/big_a)*ri(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def fS(freqs,sc):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sc>=1:
  return 0.0
 return-sum((1-sc)*(f/n)*math.log((1-sc)*(f/n))for f in freqs)
def sD(freqs,sc,split):
 base=fS(freqs,sc)
 if sc>0 and split>0:
  return base+sc*math.log(split/sc)
 return base
def lU(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sc=v1/(n+v1)if n+v1>0 else 0.0
 return(fS(freqs,sc),sD(freqs,sc,v1),sc)
def kq(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def iw(ps,qs):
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
def kn_qs(freqs,pa=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pa*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pa,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fA(freq):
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
 _,_,_,_,c1,c2,c3=fA(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def kX(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kq(qs),kq(qms),lam
def g3(freq):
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
def kW(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kq(jm_qs(freqs)),g3(freq))
def pA(freq,n3=5,pa=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>n3 for f in freqs];rg=n if n_q is None else n_q
 qs=[(f-pa)/rg if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sc=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sn=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sc/sn if sn else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kq(qs),"alpha":alpha,"r":sc,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def g2(freq):
 raw=pA(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,n3=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>n3 for f in freqs];rg=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rg if s and rg else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kq(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def lD(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def eH(freq,kmax=10,qO=False,use_z=True,jm=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 p4=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(p4):
  q=p4[idx-1]if idx else 0;t=(p4[idx+1]if idx+1<len(p4)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in p4 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jm is not None:
  b=jm;a=rP([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if qO else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=rP(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def nS(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sl(freq,kmax=10,qO=False,use_z=True,jm=None,
 sc=None,pa="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=eH(freq,kmax=kmax,qO=
  qO,use_z=use_z,jm=jm)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sc is None else sc
 def pp(k):
  if pa=="none":
   return float(k)
  if pa=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return nS(k,b)
 fstars=[pp(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kq(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jj(freq):
 raw=sl(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def cO(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def g1(sE):
 items=sorted(sE.items())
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
def bx(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hu(freq):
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
def dE(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=g1(freq);h_bits=cQ(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def e9(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mm(x):
 return math.ceil(math.log2(x))if x>1 else 0
def k3(seq):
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
def rH(seq,lT=None):
 parse=k3(seq);v=(len(set(seq))if lT is None else lT)
 literal=mm(max(v,1))
 bits=sum(mm(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mm(max(parse["dict_size"],1))
 return parse,float(bits)
def rI(seq):
 n=len(seq);freq=iM(seq)
 h_bits=(cQ(freq)/math.log(2)if n else 0.0);parse,bits=rH(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def lJ(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jh(seq):
 sent="__sentinel__";r4=set(seq)
 while sent in r4:
  sent+="_"
 return sent
def hz(ranks):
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
def bP(ranks):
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
def lq(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sh(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def by(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def oW(seq,fI="first",pX=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=lJ)
 if fI=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=bP([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jh(seq);ext=seq+[sent]
  if fI=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hz([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sh(last)
 if pX is not None:
  he=list(pX)
 elif sent is not None:
  he=[sent]+alphabet
 else:
  he=alphabet
 mtf=lq(last,he)
 h_mtf_bits=by(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=by(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 ms=[];idx=primary_index
 for _ in range(m):
  ms.append(last[idx]);idx=lf[idx]
 r9=ms[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  r9==ext,}
def qe(seq,nt=2,method="C",lQ=True,pV=None):
 seq=list(seq);n=len(seq);sz=len(set(seq))
 sA=(sz if pV is None else pV)
 contexts={o:{}for o in range(nt+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;i5=None
  for order in range(nt,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();ra=contexts[order].get(ctx)
   if not ra:
    escape_counts[order]+=1
    continue
   total=sum(ra.values());distinct=len(ra);c=ra.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;i5=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if i5 is None:
   i5= -1;prob*=(1/sA if sA>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(i5)
  if lQ or i5<0:
   top=nt
  else:
   top=i5
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   ra=contexts[order].setdefault(ctx,Counter());ra[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nh(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def o6(seq,ns=2,alpha=0.5,prior=0.5,j0=None):
 seq=list(seq);n=len(seq);sz=len(set(seq))
 sy=(sz if j0 is None else j0);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def rT(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(ns,t)+1)]
  for ctx in path:
   rT(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*sy)if sy>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jc=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if sy>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*sy))
  mp=None;mo=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==ns:
    new_pw=node["log_pe"]
   else:
    if mp is not None:
     node["sum_child"]+=(mo-mp)
    new_pw=nh(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mp,mo=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jc;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def p1(node,depth,ns=2,prior=0.5):
 if depth==ns:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def i9(seq,tie="min_repr",kg="overlap",n3=2,cap=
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
  if kg=="nonoverlap":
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
  if best<n3:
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
def fh(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fh(a,rules)+fh(b,rules)
def eE(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=i9(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mm(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pd(seq,alpha0=0.5,n3=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def ny(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[ny(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  bQ=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=n3 and(not guard or bQ>st["tc"][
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
def nI(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def ge(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def oy(freq,m,alloc="primary"):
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
def nK(seq,m=None,alloc="primary",eo="asc",rv=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=iM(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if eo=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=ge(freq)
 q=oy(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nA=(list(range(n))if rv else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nA:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rk=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rk+math.log2(x_final)
 else:
  total_bits=float(8*(rk+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qB=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qB[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qB[slot]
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
 pl=list(reversed(seq))if rv else list(seq)
 decode_ok=bool(ok and decoded==pl)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rk,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rk-len
  (stack),"decoded":decoded}
def gf(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def n1(seq,table_l=None,alloc="primary",eo="asc",
 rv=False,end_state=None,hx=None,spread=2654435761):
 seq=list(seq);freq=iM(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if eo=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=ge(freq)
 q=oy(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gf(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nA=(list(range(n))if rv else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nA:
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
 initial=cur;rk=sum(nb_by_pos)
 if hx is None:
  hx=r_bits
 total_bits=float(hx+rk)if n else 0.0;stack=list(emitted)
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
 pl=list(reversed(seq))if rv else list(seq)
 decode_ok=bool(ok and decoded==pl and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rk,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rk if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fr(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fq(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fr(m)
 return q+1+(b-1 if rem<cutoff else b)
def dB(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fr(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def fF(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return ge(freq)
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
def iO(ids,nJ="freq_desc",ru=None,unary="zeros_one"):
 ids=list(ids);freq=iM(ids);order=fF(ids,freq,nJ)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if ru is not None:
  m_star=ru
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fq(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fq(r,m_star)for r in occ_ranks]
 codewords={x:dB(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fr(m_star);ok=True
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
def dy(v):
 return 2*(v.bit_length()-1)+1
def dx(v):
 fl=v.bit_length()-1
 return dy(fl+1)+fl
def dz(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fm(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def ex(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def et(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return ex(fl+1)+suffix
def eB(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def bR(v):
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
def eK(v):
 return"0"*(v-1)+"1"
hD=(("delta",et,dx),("gamma",
 ex,dy),("omega",eB,dz)
 ,("fibonacci",bR,fm),("unary",eK,
 lambda v:v))
def eV(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def eU(bits,pos):
 head,pos=eV(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def eW(bits,pos):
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
dL={"delta":eU,"gamma":eV,"omega":
 eW}
def kn(ids,nJ="freq_desc",offset=0):
 ids=list(ids);freq=iM(ids);order=fF(ids,freq,nJ)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in hD:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=dL[label](bits,pos)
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
def ly(freq,limit=10,m7=False,qE=False,
 ey=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mm(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=ge(freq);rank={x:i for i,x in enumerate(asc)}
 def so(x):
  return-rank[x]if qE else rank[x]
 sp=[(freq[x],0,so(x),x)for x in asc]
 sp.sort(key=lambda t:(t[0],t[1],t[2]))
 if ey:
  queue=sorted(sp,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sp)
 for _level in range(used,1,-1):
  p9=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];p9.append((a[0]+b[0],1,len(p9),(a,b)))
  merged=sp+p9
  merged.sort(key=lambda t:(t[0],-t[1]if m7 else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def r0(ids,limit=10,**kw):
 ids=list(ids);freq=iM(ids)
 lengths,feasible,used=ly(freq,limit,**kw);codewords={}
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
on="\uffffNYT"
def ox(counts,distinct,lt,iT,fv):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fv is not None:
   weight=counts.get(x,0)+(fv or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if iT:
  heap.append((lt,0,on,len(distinct),("leaf",on)))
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
def jE(seq,bitstring,distinct,width,kU,lt,
 lC,fv):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rA=(lC or fv is not None or len(counts)<v)
  root,_paths,qY=ox(counts,distinct,lt,rA,
   fv)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==on:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(kU):
    return False,pos,len(bitstring)-pos
   symbol=kU[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def q0(seq,lt=1.0,lC=False,iU="id_asc",
 jt=False,fR=False,fv=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jt:
  width=mm(v+1)
 else:
  width=mm(v)
 if iU=="first":
  kU=[]
  for x in seq:
   if x not in kU:
    kU.append(x)
 else:
  kU=list(distinct)
 px={x:i for i,x in enumerate(kU)};counts={};rows=[];mg=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jd=x in counts;gM=counts.get(x,0)
  if fR:
   counts[x]=gM+1
  rA=(lC or fv is not None or len(counts)<v)
  _root,paths,qY=ox(counts,distinct,lt,rA,
   fv)
  if jd:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fv is not None or jd or fR:
   code=paths[x]
   if jd:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   p3=paths[on];fixed=format(px[x],"b").zfill(width)if width else""
   code=p3+fixed;split[0]+=len(p3);split[1]+=width
  if not jd:
   first_bits[x]=len(code)
  cum+=len(code);mg.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jd,gM,code,len(code),cum))
  if not fR:
   counts[x]=gM+1
 bitstring="".join(mg)
 fu=(lC or fv is not None or len(counts)<v)
 _root,final_paths,final_depths=ox(counts,distinct,lt,
  fu,fv)
 if fR:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=jE(seq,bitstring,distinct,width,
   kU,lt,lC,fv)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fa(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mm(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;ry=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,on,v,nyt))
  ry(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);o0=c1 or c2
   if o0:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    o0))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def jQ(seq,i,window,max_len,overlap,jp):
 n=len(seq);oU,best_d=0,0;rN=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=rN if overlap else min(rN,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>oU or(jp and ell==oU and ell>0):
   oU,best_d=ell,d
   if oU==rN and not jp:
    break
 return oU,best_d
def no(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jp=False,g4=True,lj=True,fy=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mm(v)if v>1 else 0;k1=(1 if g4 else 0)+width
 mB=mm(window)if window>1 else 0
 pC=mm(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,qX=jQ(seq,i+1,window,max_len,overlap,jp
    )
   if pg>=ell+1:
    gT=True
  if gT:
   charge=k1;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lj else 0)+mB+pC);cum+=charge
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
def f8(seq,order):
 freq=iM(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return ge(freq)
def k9(codes,initial,offset=0,cap=None,oY=None,lk=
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
  out.extend(cur);skip=(lk is not None and len(prev)>=lk)
  if not skip:
   if cap is not None and oY=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and oY=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def pR(seq,order="sorted",offset=0,cap=None,oY=None,
 lk=None,lV="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=f8(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lk is not None and len(w)>=lk:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and oY=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and oY=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,qZ,rS in raw:
  if lV=="fixed_final":
   width=mm(max(2,final_size))
  elif lV=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mm(vv))
  elif lV=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mm(rS+1))
  else:
   width=max(1,mm(rS))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,rS),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,rS))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=k9([e[2]for e in emissions],initial,offset=offset,cap=cap,
  oY=oY,lk=lk)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bq(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);lR=limit if feasible else mm(m)
 order={x:i for i,x in enumerate(alphabet)}
 sp=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sp)
 for _level in range(lR,1,-1):
  p9=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];p9.append((a[0]+b[0],1,len(p9),(a,b)))
  queue=sorted(sp+p9,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def jH(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def gQ(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jp=False,header_mode="primary",iz=4,pT=15,
 po=False,kH=False,oZ=False,g6=False,
 cg=None):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if g6:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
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
 if oZ:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bq(freq,alphabet,pT)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=jH(lengths,alphabet)
  pI={x:codes[x]for x in ll_alphabet if x in codes}
  km={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if po:
   w_ll=mm(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bq(ll_freq,ll_alphabet,pT)
  if kH:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bq(dist_freq,dist_alphabet,pT)
  pI=jH(ll_lengths,ll_alphabet)
  km=jH(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif oZ:
  header=3+iz*len(alphabet)
 else:
  k2=(len(ll_alphabet)if cg is None else
   cg)
  header=(3+iz*k2+iz*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;j1=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   j1.append(pI[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);j1.append(pI[("len",ell)])
   j1.append(km[arg])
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
 j1.append(pI[("eob",)]);bits="".join(j1)
 rev_ll={c:x for x,c in pI.items()}
 qo={c:x for x,c in km.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qo),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qo:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qo[hit_d]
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
def cY(seq,pos,fn,mode):
 if mode=="single":
  return 0
 if fn:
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
  if fn:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bC(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def io(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jp=False,gL="primary",nO=4,iz=4
 ,header_mode="primary",pT=15,g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if g6:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 gK=[];rZ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rZ.append((start,arg))
  else:
   nV=rZ[0][0]if rZ else start
   gK.append((nV,list(rZ),ell,arg));rZ=[]
 if rZ:
  gK.append((rZ[0][0],list(rZ),0,0))
 n_ctx=bC(gL);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fn=True
 for _start,lits,_ell,_d in gK:
  for pos1,sym in lits:
   ctx=cY(seq,pos1-1,fn,gL);fn=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bq(lit_freq[c],distinct,64 if pT is
  None else pT)for c in range(n_ctx)]
 nc=[jH(lit_lengths[c],distinct)for c in range(n_ctx)]
 mr=sorted({(len(lits),ell)for _s,lits,ell,_d in gK})
 cmd_alphabet=mr+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in gK:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bq(cmd_freq,cmd_alphabet,64 if pT is
  None else pT)
 mq=jH(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(nO)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*nO;explicit=0;gI=[]
 for _s,_lits,ell,d in gK:
  if not ell:
   gI.append(None)
   continue
  if nO and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;gI.append(sym)
  if nO:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:nO]
 dist_lengths=bq(dist_freq,dist_alphabet,64 if pT
  is None else pT)
 km=jH(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+iz*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;j1=[]
 for idx,(start,lits,ell,d)in enumerate(gK,1):
  pair=(len(lits),ell);q8=cmd_lengths[pair];j1.append(mq[pair])
  pG=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   pG.append(ln);j1.append(nc[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pb=0
  if ell:
   sym_d=gI[idx-1];pb=dist_lengths[sym_d]
   j1.append(km[sym_d]);kf=start+len(lits)
   for j in range(ell):
    allocated[kf-1+j]+=(q8+pb)/ell
    covered_counts[seq[kf-1+j]]+=1
  charge=q8+sum(pG)+pb;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),q8,
   pb,tuple(pG),sum(pG),charge,payload))
  gN=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);gN+=seq[cs-1:cs-1+ell]
  for x in set(gN):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 j1.append(mq[("eob",)]);bits="".join(j1)
 sd={c:x for x,c in mq.items()}
 se=[{c:x for x,c in codes.items()}for codes in nc]
 qo={c:x for x,c in km.items()}
 rM=max((len(c)for c in sd),default=0)
 rO=[max((len(c)for c in rev),default=0)for rev in se]
 pU=max((len(c)for c in qo),default=0)
 def qj(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;o9=[];ca=True
 while True:
  sym,pos2=qj(sd,pos,rM)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if gL=="single":
    ctx=0
   elif ca:
    base=0;ctx=(2*base+(len(decoded)%2)if gL=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if gL=="primary":
     ctx=base
    elif gL=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   ca=False;lit,pos2=qj(se[ctx],pos,rO[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qj(qo,pos,pU)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(o9):
     ok=False
     break
    d=o9[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if nO:
    o9=[d]+[x for x in o9 if x!=d];o9=o9[:nO]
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
def jJ(sE,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 ss=sum(sE.get(x,0)for x in alphabet)
 if rest<=0 or ss<=0:
  return q
 raw={x:rest*sE.get(x,0)/ss for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-sE.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def om(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jp=False,nO=3,fse_l=4096,g5="fse",
 iz=4,header_mode="primary",pT=15,g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if g6:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qy=[];rZ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rZ.append((start,arg))
  else:
   nX=rZ[0][0]if rZ else start
   qy.append((nX,list(rZ),ell,arg));rZ=[]
 if rZ:
  qy.append((rZ[0][0],list(rZ),0,0))
 fw=[];iX=[]
 for _s,lits,_ell,_d in qy:
  for pos1,sym in lits:
   fw.append(pos1);iX.append(sym)
 lit_n=len(iX);lit_freq=Counter(iX);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=jJ(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,64 if pT is
   None else pT)
  for pos1,sym in zip(fw,iX):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  iN=list(iX);fse_ok=True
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
   x=iX[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fw[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;iN=[]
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
   iN.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and iN==iX and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qy})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qy);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qy if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qy if ell);ring=[]
 ring_hits=[0]*nO;explicit=0;repeat_n=0;lF=[]
 for _s,_lits,ell,d in qy:
  if not ell:
   lF.append(None)
   continue
  if nO and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  lF.append(sym)
  if nO:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:nO]
 lw={s for s in lF if s}
 of_alphabet=([("R",k+1)for k in range(nO)if("R",k+1)in lw
  ]+sorted((s for s in lw if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in lF if s)
 limit=64 if pT is None else pT
 ll_lengths=bq(ll_freq,ll_alphabet,limit)
 ml_lengths=bq(ml_freq,ml_alphabet,limit)
 of_lengths=bq(of_freq,of_alphabet,limit)
 pI=jH(ll_lengths,ll_alphabet)
 pW=jH(ml_lengths,ml_alphabet)
 p6=jH(of_lengths,of_alphabet)
 cd=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+iz*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cd)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qw=0;ki=0;j1=[];iF=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qy,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=lF[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+iF
  if ell:
   kf=start+ll
   for j in range(ell):
    allocated[kf-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kf-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;ki+=charge
  qw+=ll_len+ml_len+of_len;j1.append(pI[ll])
  if ell:
   j1.append(pW[ell]);j1.append(p6[of_sym])
  kd=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kd,lit_nb,ll_len,ml_len,
   of_len,charge,ki))
  gN=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gN+=seq[cs-1:cs-1+ell]
  for x in set(gN):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qw+=eob_len;j1.append(pI[("eob",)])
 bits="".join(j1);payload=lit_bits+qw
 rev_ll={c:x for x,c in pI.items()};rev_ml={c:x for x,c in pW.items()}
 rev_of={c:x for x,c in p6.items()}
 def qj(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];ne=list(iN);pos=0;ok=fse_ok;o9=[]
 while ok:
  sym,pos2=qj(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(ne):
   ok=False
   break
  decoded.extend(ne[:ll]);ne=ne[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qj(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qj(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(o9):
    ok=False
    break
   d=o9[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if nO:
   o9=[d]+[x for x in o9 if x!=d];o9=o9[:nO]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not ne and pos==qw==len(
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
def pL(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jp=False,hg=16,g5="fixed",lM=
 8,header_mode="primary",g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 width_v=max(1,mm(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g6:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qy=[];rZ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rZ.append((start,arg))
  else:
   nX=rZ[0][0]if rZ else start
   qy.append((nX,list(rZ),ell,arg));rZ=[]
 if rZ:
  qy.append((rZ[0][0],list(rZ),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qy for _p,sym in lits)
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def mP(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ki=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qy,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*mP(ll);ml_ext=8*mP(ell-4)if ell else 0
  p7=hg if ell else 0
  charge=(lM+ll_ext+ml_ext+p7+lit_bits);ki+=charge
  split["token"]+=lM;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=p7;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kf=start+ll;per=(lM+ll_ext+ml_ext+p7)/ell
   for j in range(ell):
    allocated[kf-1+j]+=per;covered_counts[seq[kf-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,lM,lit_bits,ll_ext,ml_ext,
   p7,charge,ki))
  gN=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gN+=seq[cs-1:cs-1+ell]
  for x in set(gN):
   covering_counts[x]+=1
 payload=ki;decoded=[]
 ne=[sym for _s,lits,_e,_d in qy for _p,sym in lits];ok=True
 for _start,lits,ell,d in qy:
  ll=len(lits)
  if ll>len(ne):
   ok=False
   break
  decoded.extend(ne[:ll]);ne=ne[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not ne)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jn(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jp=False,mt="cheapest",g5="fixed",
 fC="primary",qF="primary",g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 width_v=max(1,mm(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g6:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mI=[];rZ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rZ.append((start,arg))
  else:
   if rZ:
    mI.append((rZ[0][0],list(rZ),0,0));rZ=[]
   mI.append((start,[],ell,arg))
 if rZ:
  mI.append((rZ[0][0],list(rZ),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mI for _p,sym in lits)
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def n0(ll):
  if qF=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def iu(ell,d):
  if mt=="copy2":
   return 24,"copy_2"
  if mt=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fC!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ki=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(mI,1):
  if lits:
   ll=len(lits);tag=8*n0(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ki+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ki))
   gN=[sym for _p,sym in lits]
  else:
   charge,label=iu(ell,d);ki+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ki))
   gN=seq[start-1:start-1+ell]
  for x in set(gN):
   covering_counts[x]+=1
 payload=ki;decoded=[]
 ne=[sym for _s,lits,_e,_d in mI for _p,sym in lits];ok=True
 for _start,lits,ell,d in mI:
  ll=len(lits)
  if ll>len(ne):
   ok=False
   break
  decoded.extend(ne[:ll]);ne=ne[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not ne)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def pQ(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jp=False,mt="cheapest",g5="fixed",
 header_mode="primary",qF="primary",g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 width_v=max(1,mm(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g6:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mI=[];rZ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rZ.append((start,arg))
  else:
   if rZ:
    mI.append((rZ[0][0],list(rZ),0,0));rZ=[]
   mI.append((start,[],ell,arg))
 if rZ:
  mI.append((rZ[0][0],list(rZ),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mI for _p,sym in lits)
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def n0(ll):
  if qF=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def iu(ell,d):
  if mt=="medium":
   return 24,"medium_copy"
  if mt=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 kO=0
 if header_mode!="excluded":
  kO=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ki=0
 split={"header":kO//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":kO//2}
 for idx,(start,lits,ell,d)in enumerate(mI,1):
  if lits:
   ll=len(lits);tag=8*n0(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ki+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ki))
   gN=[sym for _p,sym in lits]
  else:
   charge,label=iu(ell,d);ki+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ki))
   gN=seq[start-1:start-1+ell]
  for x in set(gN):
   covering_counts[x]+=1
 payload=ki;decoded=[]
 ne=[sym for _s,lits,_e,_d in mI for _p,sym in lits];ok=True
 for _start,lits,ell,d in mI:
  ll=len(lits)
  if ll>len(ne):
   ok=False
   break
  decoded.extend(ne[:ll]);ne=ne[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=kO+payload;ok=bool(ok and decoded==seq and not ne)
 return{"total":total,"header":kO,"preamble":kO,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nl(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jp=False,qk=4,g5="fixed",header_mode=
 "primary",g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 width_v=max(1,mm(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g6:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;kN=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ki=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];nN= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;gN=[arg]
  else:
   d=arg;pD=mm(ell)
   if qk>0 and d in ring:
    nN=ring.index(d);charge=4+pD;split["rep_match"]+=charge
   else:
    nN= -1;charge=20+pD;split["explicit_match"]+=charge
   if qk>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qk:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   gN=seq[start-1:start-1+ell]
  ki+=charge
  elements.append((idx,kind,start,ell,d,nN,charge,ki))
  for x in set(gN):
   covering_counts[x]+=1
 payload=ki;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=kN+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":kN,"preamble":kN,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def pO(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jp=False,sf=32,g5="fixed",header_mode=
 "primary",n3=8,g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 width_v=max(1,mm(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g6:
   raw.append(("literal",i));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sf):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ki=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hm=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hm;split["control"]+=8;split["literal_payload"]+=hm
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   gN=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,ki+charge))
  else:
   _k,start,d,ell=item
   if ell<=n3:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gN=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,ki+charge))
  ki+=charge
  for x in set(gN):
   covering_counts[x]+=1
 payload=ki;decoded=[];ok=True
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
def nk(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jp=False,block=8,g5="fixed",header_mode=
 "primary",match_charge=16,g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 width_v=max(1,mm(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g6:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rB=len(raw)
 blocks=(rB+block-1)//block if rB else 0;full_blocks=rB//block
 partial_items=rB%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ki=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  il=block if idx<=full_blocks*block else partial_items
  li=8.0/il if il else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+li
   allocated[start]+=charge;gN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+li;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gN=seq[start:start+ell]
  ki+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ki if ki!=int(ki)else int(
   ki)))
  for x in set(gN):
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
def nn(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jp=False,block=8,g5="fixed",header_mode=
 "primary",match_charge=16,g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 width_v=max(1,mm(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g6:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jQ(seq,i,window,max_len,overlap,jp)
  gT=ell<min_match
  if lazy and not gT and i+1<n:
   pg,_dn=jQ(seq,i+1,window,max_len,overlap,jp)
   if pg>=ell+1:
    gT=True
  if gT:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rB=len(raw)
 blocks=(rB+block-1)//block if rB else 0;full_blocks=rB//block
 partial_items=rB%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ki=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  il=block if idx<=full_blocks*block else partial_items
  li=8.0/il if il else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+li
   allocated[start]+=charge;gN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+li;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gN=seq[start:start+ell]
  ki+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ki if ki!=int(ki)else int(
   ki)))
  for x in set(gN):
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
def f7(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def k6(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jp=False,block=8,g5="fixed",header_mode=
 "primary",match_charge=16,g6=False,ce=None):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 width_v=max(1,mm(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if g6:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=ce if ce else f7(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=jQ(chunk,i,eff_w,cap,overlap,jp);gT=ell<min_match
   if lazy and not gT and i+1<len(chunk):
    lb2=ce if ce else f7(i+1)
    pg,_dn=jQ(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jp)
    if pg>=ell+1:
     gT=True
   if gT:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g5=="huffman":
  lit_lengths=bq(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 dG=[0]*len(chunks)
 for item in raw:
  dG[item[0]]+=1
 blocks=sum((c+block-1)//block for c in dG)
 full_blocks=sum(c//block for c in dG)
 partial_blocks=sum(1 for c in dG if c%block)
 partial_items=dG[-1]%block if dG else 0;o2=Counter()
 im=[];kV=[]
 for item in raw:
  ci=item[0];hn=o2[ci];o2[ci]+=1;bi=hn//block
  kV.append((ci,bi))
 ik=Counter(kV);block_starts=[];je=set()
 for item,key in zip(raw,kV):
  if key not in je:
   je.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ki=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 eD=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  li=8.0/ik[kV[idx-1]]
  g0=(16.0/dG[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+li+g0;allocated[start]+=charge
   gN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+li+g0
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gN=seq[start:start+ell]
  eD[ci]+=base;ki+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),ki if ki!=int(ki)else
   int(ki)))
  for x in set(gN):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  q3=(dG[ci]+block-1)//block
  eD[ci]+=8*q3+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),dG[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),eD[ci])for ci in range(len(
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
def l7(of,ring,ja):
 if ja and of in ring:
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
 if ja:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def pS(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jp=False,ja=True,g5=
 "huffman",header_mode="primary",kz=0,g6=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 px={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mm(v))if v>1 else 1
 j3=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(j3):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if g6:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,px[block[i]],None
     ))
    i+=1
    continue
   ell,d=jQ(block,i,window,max_len,overlap,jp)
   gT=ell<min_match
   if lazy and not gT and i+1<len(block):
    pg,_dn=jQ(block,i+1,window,max_len,overlap,jp)
    if pg>=ell+1:
     gT=True
   if gT:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,px[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=l7(d,ring,ja);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 dF=[0]*len(j3)
 for item in raw:
  dF[item[0]]+=1
 ha=[];ez=[];block_headers=[]
 for bi in range(len(j3)):
  items=[r for r in raw if r[0]==bi];nr=Counter(r[9]for r in items)
  pE=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=g1(nr);ll,_,_=g1(pE)
  ha.append(ml);ez.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nr)+4*len(pE))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ki=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 eC=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and g5=="fixed":
   nq=width_v
  else:
   nq=ha[bi][sym]
  iV=ez[bi][ls]if ls is not None else 0
  ky=extra+(kz if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nq;split["length_tree"]+=iV
  split["extra_offset"]+=ky;ig=nq+iV+ky
  element_bases.append(ig)
  g0=(block_headers[bi]/dF[bi]if dF[
   bi]else 0.0)
  charge=ig+g0
  if kind=="literal":
   allocated[start]+=charge;gN=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gN=seq[start:start+ell]
  eC[bi]+=ig;ki+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),ki if ki!=int(
   ki)else int(ki)))
  for x in set(gN):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(j3):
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
     if ja:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if ja:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),dF[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),eC[bi])for bi in range(len(
  j3)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(j3),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in ha),"length_distinct":sum(
  len(x)for x in ez),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bD(sg):
 bits=bin(sg+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def j4(seq,block_size=4096,su=True,sv=True,sx=True
 ,eF=False,group_size=50,header_mode="primary",iI=
 False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq))
 j3=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];rQ=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];gZ=0;ki=0.0;decoded=[];ok=True
 for bi,block in enumerate(j3):
  base=bi*block_size;eq=ge(set(block));sent=jh(block)
  if eF:
   alphabet=[sent]+eq
  else:
   alphabet=eq+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if su:
   ext=block+[sent];order=bP([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   iv=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   iv=[base+j for j in range(len(block))]
  if sv:
   mtf=lq(last,alphabet)
  else:
   mtf=[]
  rQ.extend(mtf)
  dp=([ln for val,ln in sh(mtf)if val==0]if sv
   else[])
  zero_runs.extend(dp);coded=[]
  if sv:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sx:
     sg=1
     while j+sg<len(mtf)and mtf[j+sg]==0:
      sg+=1
     cover=tuple(range(j,j+sg))
     for sym in bD(sg):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sg
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;ir=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;ir=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if iI:
   width=max(1,mm(ir))if ir>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    ir)}
   lK=0
  else:
   lengths=bq(freq,list(range(ir)),20);lK=5
   qf=lengths[0]
   for sym in range(ir):
    lK+=1+2*abs(lengths[sym]-qf);qf=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(ir))
  groups= -(-len(coded)//group_size);gZ+=groups;fH=3+15+groups
  iQ=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  ke=sum(lengths[sym]for sym,_k,_c in coded)
  p8=(iQ+fH+lK);block_headers.append(iQ)
  block_overheads.append(p8);split["block_header"]+=iQ
  split["selector"]+=fH;split["table_header"]+=lK
  split["coded"]+=ke
  per_block.append((bi,len(block),a_size,primary_index,len(
   dp),len(coded),groups,p8+ke))
  spread=(p8+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+p8/len(coded);ki+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),ki if ki!=int(ki)else
    int(ki)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);nQ=set()
   for j in cover:
    pos=iv[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;nQ.add(seq[pos])
   for x in nQ:
    covering_counts[x]+=1
  if sv:
   for j,v in enumerate(mtf):
    if v==0 and iv[j]is not None:
     covered_counts[seq[iv[j]]]+=1
  sp=[sym for sym,_k,_c in coded]
  if iI:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sp)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=jH(lengths,list(range(ir)))
   bitstr="".join(codes[sym]for sym in sp)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sp or consumed!=ke:
   ok=False
  if sv:
   rR=[];rZ=[]
   for sym in got:
    if sym==eob:
     break
    if sx and sym in(0,1):
     rZ.append(sym)
     continue
    if rZ:
     sg=sum((d+1)*(1<<k)for k,d in enumerate(rZ))
     rR.extend([0]*sg);rZ=[]
    rR.append(0 if sym==0 else sym-1)
   if rZ:
    sg=sum((d+1)*(1<<k)for k,d in enumerate(rZ))
    rR.extend([0]*sg)
   lst=list(alphabet);pB=[]
   for idx in rR:
    x=lst[idx];pB.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   pB=[alphabet[sym]for sym in got if sym!=eob]
  if su:
   starts={}
   for pos,x in enumerate(sorted(pB,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in pB:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   ms=[];idx=primary_index
   for _ in range(len(pB)):
    ms.append(pB[idx]);idx=lf[idx]
   r9=ms[::-1];mh=r9[:-1]
   if r9!=ext:
    ok=False
  else:
   mh=pB
  if mh!=block:
   ok=False
  decoded.extend(mh)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(j3),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":rQ,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":gZ,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dn(value):
 return 8*(-(-max(1,value.bit_length())//7))
def sF(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jp=False,qk=4,cK=
 False,cm=True,j9="choice",container_mode=
 "primary",fx=2):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 wlit=max(1,mm(v))if v else 0
 kb=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;ki=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kb):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=jQ(chunk,i,window,max_len,overlap,jp)
   gT=ell<min_match
   if lazy and not gT and i+1<m:
    pg,_dn=jQ(chunk,i+1,window,max_len,overlap,jp)
    if pg>=ell+1:
     gT=True
   if gT:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];lM=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=fx+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pD=mm(ell)
    if qk>0 and arg in ring:
     slot=ring.index(arg);charge=4+pD;tkind="rep_match"
    else:
     slot= -1;charge=20+pD;tkind="explicit_match"
    if qk>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qk:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lM+=charge
  props=8 if(cm or ci==0)else 0;iZ=40+props
  g9=lM+32;fP=24;eM=m*wlit
  if j9=="uncompressed":
   choice="uncompressed"
  elif j9=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if iZ+g9<=fP+
    eM else"uncompressed")
  if cK or ci==0:
   reset="dict+state+props"
  elif cm:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   iQ=iZ;hm=g9
  else:
   iQ=fP;hm=eM;reset="uncompressed"
  chunk_headers+=iQ;chunk_payloads+=hm
  sj=(fP+eM-iQ-hm)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iQ,hm,sj))
  counts[choice+"_chunk"]+=1;spread=iQ/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   ko=32/m
   for t in range(m):
    allocated[base+t]+=ko
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;ki+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ki))
    element_bases.append(charge);gN=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(gN):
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
   ki+=hm
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hm,ki))
   element_bases.append(hm)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 j7=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+j7)//8
  )
 varints=(dn(1),dn(unpadded),dn(n)
  )
 m5=8+sum(varints);kT=m5+(-m5)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":j7,"index":kT,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kb),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dQ=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
cV=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
cU=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
co=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cx(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(dQ)-1):
  if dQ[idx]<=ml<dQ[idx+1]:
   return(257+idx,dQ[idx],cV[idx])
 return 285,258,0
def bW(of):
 of=min(max(of,1),32768)
 for idx in range(len(cU)-1):
  if cU[idx]<=of<cU[idx+1]:
   return(idx,cU[idx],co[idx])
 return(29,cU[29],co[29])
def l5(lengths):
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
def mW(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jp=False,j2="dynamic",container_mode="primary",
 i1=None,cf=0):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 wlit=max(1,mm(v))if v else 0
 if i1:
  chunks=[seq[i:i+i1]for i in range(0,n,i1)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ki=0;decoded=[];ok=True;pn=tuple(0 for _ in range(286))
 kE=tuple(0 for _ in range(30));pm=tuple(0 for _ in range(19))
 mR=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*i1 if i1 else 0);m=len(chunk)
  es=ge(set(chunk))
  sym_of={x:i for i,x in enumerate(es)};raw=[]
  if j2=="stored":
   raw=[]
  elif j2=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jQ(chunk,i,window,max_len,overlap,jp);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pg,_dn=jQ(chunk,i+1,window,max_len,overlap,jp
      )
     if pg>=ell+1:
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
    ll_freq[cx(ell)[0]]+=1;dist_freq[bW(arg)[0]]+=1
  if j2!="stored":
   ll_freq[256]+=1
  if j2 in("dynamic","static"):
   g7=bq(ll_freq,list(range(286)),15)
   eu=bq(dist_freq,list(range(30)),15)
  elif j2=="fixed":
   g7={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eu={x:5 for x in range(30)}
  else:
   g7={x:0 for x in range(286)};eu={x:0 for x in range(30)}
  rG=[g7[x]for x in range(286)]
  mC=[eu[x]for x in range(30)]
  if j2 in("dynamic","static"):
   rle=l5(rG+mC);q7=Counter(sym for sym,_t,_e in rle)
   gH=bq(q7,list(range(19)),7)
   table=sum(gH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif j2=="fixed":
   rle=[];gH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pn=tuple(rG);kE=tuple(mC)
   pm=tuple(gH[x]for x in range(19));mR=list(rle)
  lM=0;lm=0;hc=0
  if j2=="stored":
   lM=m*wlit;ki+=lM
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lM,
    ki))
   element_bases.append(lM)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=g7[sym_of[arg]];lm+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cx(ell);dsym,_db,dextra=bW(arg)
     charge=(g7[lsym]+lextra+eu[dsym]+dextra);hc+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gN=chunk[start:start+ell]
     for x in set(gN):
      covering_counts[x]+=1
     for x in gN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lM+=charge;ki+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ki))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pk=(0 if j2=="stored"else g7[256])
  if j2!="stored":
   ki+=pk
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pk,
    ki))
   element_bases.append(pk);counts["eob"]+=1
  if j2=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lM+pk))%8
  gzip_header=80+cf;trailer=64;fL=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fL=0
  hd=(gzip_header+block_header+fL+lM+
   pk+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=fL;split["tokens"]+=lM;split["eob"]+=pk
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lm+hc,lm,hc
   ,gzip_header,block_header,fL,lM,pk,padding,
   trailer,hd))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pn
  ,"dist_lengths":kE,"cl_lengths":pm,"rle":mR,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oj(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jp=False,j2="dynamic",container_mode="primary",
 i1=None,cf=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 wlit=max(1,mm(v))if v else 0
 if i1:
  chunks=[seq[i:i+i1]for i in range(0,n,i1)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ki=0;decoded=[];ok=True;pn=tuple(0 for _ in range(286))
 kE=tuple(0 for _ in range(30));pm=tuple(0 for _ in range(19))
 mR=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*i1 if i1 else 0);m=len(chunk)
  es=ge(set(chunk))
  sym_of={x:i for i,x in enumerate(es)};raw=[]
  if j2=="stored":
   raw=[]
  elif j2=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jQ(chunk,i,window,max_len,overlap,jp);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pg,_dn=jQ(chunk,i+1,window,max_len,overlap,jp
      )
     if pg>=ell+1:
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
    ll_freq[cx(ell)[0]]+=1;dist_freq[bW(arg)[0]]+=1
  if j2!="stored":
   ll_freq[256]+=1
  if j2 in("dynamic","static"):
   g7=bq(ll_freq,list(range(286)),15)
   eu=bq(dist_freq,list(range(30)),15)
  elif j2=="fixed":
   g7={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eu={x:5 for x in range(30)}
  else:
   g7={x:0 for x in range(286)};eu={x:0 for x in range(30)}
  rG=[g7[x]for x in range(286)]
  mC=[eu[x]for x in range(30)]
  if j2 in("dynamic","static"):
   rle=l5(rG+mC);q7=Counter(sym for sym,_t,_e in rle)
   gH=bq(q7,list(range(19)),7)
   table=sum(gH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif j2=="fixed":
   rle=[];gH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pn=tuple(rG);kE=tuple(mC)
   pm=tuple(gH[x]for x in range(19));mR=list(rle)
  lM=0;lm=0;hc=0
  if j2=="stored":
   lM=m*wlit;ki+=lM
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lM,
    ki))
   element_bases.append(lM)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=g7[sym_of[arg]];lm+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cx(ell);dsym,_db,dextra=bW(arg)
     charge=(g7[lsym]+lextra+eu[dsym]+dextra);hc+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gN=chunk[start:start+ell]
     for x in set(gN):
      covering_counts[x]+=1
     for x in gN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lM+=charge;ki+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ki))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pk=(0 if j2=="stored"else g7[256])
  if j2!="stored":
   ki+=pk
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pk,
    ki))
   element_bases.append(pk);counts["eob"]+=1
  if j2=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lM+pk))%8
  zlib_header=16+cf;trailer=32;fL=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fL=0
  hd=(zlib_header+block_header+fL+lM+
   pk+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=fL;split["tokens"]+=lM;split["eob"]+=pk
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lm+hc,lm,hc
   ,zlib_header,block_header,fL,lM,pk,padding,
   trailer,hd))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pn
  ,"dist_lengths":kE,"cl_lengths":pm,"rle":mR,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def qS(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jp=False,j2="dynamic",container_mode="primary",
 i1=None,cf=0):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 wlit=max(1,mm(v))if v else 0
 if i1:
  chunks=[seq[i:i+i1]for i in range(0,n,i1)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 ki=0;decoded=[];ok=True;pn=tuple(0 for _ in range(286))
 kE=tuple(0 for _ in range(30));pm=tuple(0 for _ in range(19))
 mR=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*i1 if i1 else 0);m=len(chunk)
  es=ge(set(chunk))
  sym_of={x:i for i,x in enumerate(es)};raw=[]
  if j2=="stored":
   raw=[]
  elif j2=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jQ(chunk,i,window,max_len,overlap,jp);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pg,_dn=jQ(chunk,i+1,window,max_len,overlap,jp
      )
     if pg>=ell+1:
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
    ll_freq[cx(ell)[0]]+=1;dist_freq[bW(arg)[0]]+=1
  if j2!="stored":
   ll_freq[256]+=1
  if j2 in("dynamic","static"):
   g7=bq(ll_freq,list(range(286)),15)
   eu=bq(dist_freq,list(range(30)),15)
  elif j2=="fixed":
   g7={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eu={x:5 for x in range(30)}
  else:
   g7={x:0 for x in range(286)};eu={x:0 for x in range(30)}
  rG=[g7[x]for x in range(286)]
  mC=[eu[x]for x in range(30)]
  if j2 in("dynamic","static"):
   rle=l5(rG+mC);q7=Counter(sym for sym,_t,_e in rle)
   gH=bq(q7,list(range(19)),7)
   table=sum(gH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif j2=="fixed":
   rle=[];gH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pn=tuple(rG);kE=tuple(mC)
   pm=tuple(gH[x]for x in range(19));mR=list(rle)
  lM=0;lm=0;hc=0
  if j2=="stored":
   lM=m*wlit;ki+=lM
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lM,
    ki))
   element_bases.append(lM)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=g7[sym_of[arg]];lm+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cx(ell);dsym,_db,dextra=bW(arg)
     charge=(g7[lsym]+lextra+eu[dsym]+dextra);hc+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gN=chunk[start:start+ell]
     for x in set(gN):
      covering_counts[x]+=1
     for x in gN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lM+=charge;ki+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ki))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pk=(0 if j2=="stored"else g7[256])
  if j2!="stored":
   ki+=pk
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pk,
    ki))
   element_bases.append(pk);counts["eob"]+=1
  if j2=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lM+pk))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cf if mi==0 else 0;fL=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   fL=0
  hd=(local_header+central_directory+eocd+extra+block_header+
   fL+lM+pk+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=fL;split["tokens"]+=lM;split["eob"]+=pk
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lm+hc,lm,hc
   ,local_header,block_header,fL,lM,pk,padding,
   central_directory,eocd,extra,hd))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pn
  ,"dist_lengths":kE,"cl_lengths":pm,"rle":mR,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if j2=="stored"else 8)}
hL=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def hX(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(hL,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def e7(header):
 return sum(header)
def qG(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kt=None):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if kt:
  chunks=[seq[i:i+kt]for i in range(0,n,kt)]or[[]]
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
 fj=0;iC=0
 if fmt in("pax","longname"):
  fj=1;iC=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 dt=0;fc=0;er=0;iQ=0;du=0
 ki=0;decoded=[];ok=True;gW=None;kF=0;qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   qD=m*wlit;data_bytes=dict_bytes+(qD+7)//8;data_bits=qD
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  gE=((data_bytes+511)//512)*512 if data_bytes else 0
  mj=gE-data_bytes
  hdr=hX(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   gW=hdr;kF=data_bytes
  iQ+=4096;du+=8*gE;dt+=data_bits
  fc+=byte_pad;er+=mj;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=gE//512
  nE.append((ei,m,fmt,data_mode,m,4096,8*gE,8*mj+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   ki+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 pj=8*512*end_blocks
 subtotal_bytes=512*fj+(512 if fj else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in nE)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 i7=8*record_bytes;ky=8*iC;mN=len(chunks)
 split={"header_name":800*mN,"header_rest":3296*mN,
  "extra_entry":ky,"data_bits":dt,"dictionary":8*
  dict_bytes*mN if data_mode=="dictionary"else 0,"byte_padding":
  fc,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in nE)),"end_blocks":pj,"record_padding":
  i7}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dt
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
 checksum=e7(gW)if gW else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":mN,
  "chunk_size":kt or 0,"window":blocking,"per_chunk":tuple(
  nE),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":du,"packed_bytes":
  du//8,"metadata":{"bytes":total_bytes,"pack":mN,
  "unpack":end_blocks,"files":mN+fj,"name_bytes":len(
  name)},"lit_bits":dt,"rep_bits":fc,"exp_bits":
  split["block_padding"],"uncomp_bits":i7,"files":mN+
  fj,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":kF,
  "data_blocks_bytes":((kF+511)//512)*512 if kF else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
fW=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def f0(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def l3(fmt,kP,pY):
 total=kP+pY+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eb(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def mw(seq,fmt="newc",trailer=True,archive_block=512,nx=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kt=None):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if kt:
  chunks=[seq[i:i+kt]for i in range(0,n,kt)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  name=b"x"
 elif nx=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 dt=0;fc=0;ki=0;decoded=[];ok=True;qd=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 kG=();kF=0;iG=0;ew=0;subtotal_bytes=0
 def iC(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def ma(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=iC(kind)
  hdr,_vals=f0(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=l3(fmt,len(hdr),len(ename));dpad=eb(fmt,len(edata))
  sr=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sr
  subtotal_bytes+=sr;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  ma(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  hdr,vals=f0(name,data_bytes,fmt=fmt,check=check)
  npad=l3(fmt,len(hdr),len(name));dpad=eb(fmt,data_bytes)
  if ei==0:
   kG=vals;kF=data_bytes;iG=check;ew=dpad
  rK=6 if fmt!="binary"else 2;split["header_magic"]+=8*rK
  split["header_fields"]+=8*(len(hdr)-rK);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  iy=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=iy
  dt+=data_bits;fc+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nE.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 if extra_entry=="hardlink":
  ma("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=f0(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=l3(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  h0=(-subtotal_bytes)%archive_block
 else:
  h0=0
 split["archive_padding"]=8*h0;total=sum(split.values())
 hm=dt
 if container_mode=="data_only":
  total=hm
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
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mN=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mN,"chunk_size":kt or 0,"window":archive_block,
  "per_chunk":tuple(nE),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(kF+ew),
  "packed_bytes":kF+ew,"metadata":{"bytes":
  total_bytes,"pack":mN,"unpack":1 if trailer else 0,"files":
  mN+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dt,"rep_bits":fc,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  mN+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":iG,"check_hex":"%08x"%iG,
  "data_bytes":kF,"data_padded_bytes":kF+ew,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":h0,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":kG,
  "header_hex":tuple("%08x"%x for x in kG),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":nE[0][5]//8 if nE else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jv=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
lZ=b"!<arch>\n";dM=b"!<thin>\n"
def jF(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def fY(data_bytes):
 return data_bytes%2
def q1(seq,fmt="primary",nx="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kt=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if kt:
  chunks=[seq[i:i+kt]for i in range(0,n,kt)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="x/"
 elif nx=="no_slash":
  member_name="identifiers"
 elif nx=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 dt=0;fc=0;ki=0;decoded=[];ok=True;qd=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 kG=();fo=();kF=0;ew=0;kA=()
 fk=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mb(jo):
  nonlocal kA,fk
  hdr,vals,renders=jF("//",len(jo),mtime=mtime,uid=uid,
   gid=gid)
  dpad=fY(len(jo));sr=60+len(jo)+dpad
  split["extra_member"]+=8*sr;counts["extra_member"]+=1;kA=vals
  fk=renders
 if fmt=="gnu"or nx=="long":
  mb((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=jF("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;kA=vals
  fk=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
   name_field="#1/11";lH=data_bytes+11;split["extra_member"]+=88
   dpad=fY(lH)
  elif fmt=="gnu"or nx=="long":
   name_field="/0";lH=data_bytes;dpad=fY(data_bytes)
  else:
   name_field=member_name;lH=data_bytes;dpad=fY(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=jF(name_field,lH,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   kG=vals;fo=renders;kF=data_bytes;ew=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dt+=data_bits
  fc+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  nE.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 total=sum(split.values());hm=0 if fmt=="thin"else dt
 if container_mode=="data_only":
  total=hm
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
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mN=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mN,"chunk_size":kt or 0,"window":68,"per_chunk":tuple(
  nE),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else kF)+
  ew),"packed_bytes":(0 if fmt=="thin"else kF)+
  ew,"metadata":{"bytes":total_bytes,"pack":mN,
  "unpack":extra_n,"files":mN+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dt,"rep_bits":fc,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":mN+
  extra_n,"extra_n":extra_n,"archive_blocks":mN+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":kF,"check_hex":str(
  kF).ljust(10),"data_bytes":kF,"data_padded_bytes":
  kF+ew,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":ew,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":kG,
  "header_hex":fo,"trailer_vals":kA,"trailer_hex":
  fk,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dU=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
cW=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def l9(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gd(value):
 return len(l9(value))
def jU(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def jT(fields):
 size=len(fields);body=l9(size)+fields;crc=jU(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dh(solid=False):
 fields=(l9(1)+l9(0)+l9(1 if solid else 0))
 return jT(fields)
def eh():
 fields=(l9(5)+l9(0)+l9(0))
 return jT(fields)
def dg(name,data_bytes,qL=None):
 if qL is None:
  qL=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,qL,32,0,2,len(name_b))
 fields=b"".join(l9(x)for x in vals)+name_b;block,crc,size=jT(fields)
 renders=tuple(tuple(l9(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gd(size)),("type",1),(
  "header_flags",1),("data_size",gd(data_bytes)),("file_flags",
  1),("unpacked_size",gd(qL)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gd(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qh(seq,rar4=False,solid=False,extra_block=None,nx=
 "primary",container_mode="primary",data_mode="wlit",kt=None,
 fK=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if kt or fK:
  size=kt or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="x"
 elif nx=="long":
  member_name="a"*101
 elif nx=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 dt=0;fc=0;ki=0;decoded=[];ok=True;qd=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 iE={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*iE[extra_block];counts["extra_member"]+=1
 first={};sC=len(chunks)if fK else 1;nU=7 if rar4 else 8
 ld=13 if rar4 else 8;split["signature"]+=8*nU*sC
 split["main_header"]+=8*ld*sC;split["end_header"]+=64*sC
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  directory=nx=="directory";stored=0 if directory else data_bytes
  qL=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dg(member_name,stored,
   qL)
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
  dt+=data_bits;fc+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nE.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 total=sum(split.values())
 hm=0 if nx=="directory"else dt
 if container_mode=="data_only":
  total=hm
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  mF=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in mF)
  for k in mF:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mN=len(chunks);total_bytes=total//8
 main_block,main_crc,lg=dh(solid)
 mL,ro,mM=eh()
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mN,"chunk_size":(kt or 4096)if(kt or
  fK)else 0,"window":51,"per_chunk":tuple(nE),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":mN,"unpack":extra_n,
  "files":mN+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dt,"rep_bits":fc,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":mN+extra_n,"extra_n"
  :extra_n,"archive_blocks":mN+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  l9(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+mN+extra_n+(2*(sC-1)if fK else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,lg,ro,mM),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,mM,ro),
  "trailer_hex":tuple(tuple(l9(x))for x in(5,0,0)),"magic":
  cW if rar4 else dU,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dN=tuple(b"MSCF")
def oE(value):
 return int(value).to_bytes(2,"little")
def oF(value):
 return int(value).to_bytes(4,"little")
def oX(seq,fO=0,reserved_area=False,nG=False,
 set_id=0,m4=0,nx="primary",container_mode="primary",
 data_mode="wlit",kt=None,iJ=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt or iJ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="x"
 elif nx=="long":
  member_name="a"*101
 elif nx=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=nx=="directory";files=len(chunks)
 folders=files if iJ else 1
 iC=12 if reserved_area else 24 if nG else 0
 extra_n=1 if reserved_area else 2 if nG else 0
 flags=0x0004 if reserved_area else 0x0003 if nG else 0
 coff_files=36+iC+8*folders;gG=16+len(member_name)+1
 data_start=coff_files+gG*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nE=[];ka=[];dt=0
 fc=0;ki=0;decoded=[];ok=True;qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dt+=data_bits;fc+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nE.append((ei,m,"cab",data_mode,m,8*gG,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 total_blocks=sum(r["blocks"]for r in ka)
 hy=sum(r["stored"]for r in ka)
 total_bytes=data_start+hy+8*total_blocks;folder_starts=[]
 cursor=data_start
 if iJ:
  for row in ka:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bz=[r["blocks"]for r in ka]if iJ else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if nG else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dt,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fc}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hm=0 if directory else dt
 if container_mode=="data_only":
  total=hm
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
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0]
 iH=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,m4,folder_starts[0],total_blocks,fO,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(oF(total_bytes)),tuple(oF(
  coff_files)),tuple(oF(folder_starts[0])),tuple(oE(
  total_blocks)),tuple(oE(fO)),tuple(oF(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(nE)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oF(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hy,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,iH,iH,first["blocks"]),
  "trailer_hex":(tuple(oF(0)),tuple(oE(iH)),tuple(
  oE(iH))),"magic":dN,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":gG,
  "trailer_padded":8,"member_name":member_name,"end_magic":(fO
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bz),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
qV=(0x60,0xEA)
def oC(value):
 return int(value).to_bytes(2,"little")
def oD(value):
 return int(value).to_bytes(4,"little")
def oB(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def oR(seq,method=0,mS=None,extended=False,do=0
 ,file_comment=0,nx="primary",container_mode="primary",data_mode=
 "wlit",kt=None):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="x"
 elif nx=="long":
  member_name="a"*101
 elif nx=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gq="identifiers.arj";directory=nx=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);le={"volume":0x04,"chapter":0x08}.get(mS,0)
 file_flags=0x01 if mS=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if do else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gq)+1+do+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nE=[];ka=[];dt=0
 fc=0;ki=0;decoded=[];ok=True;qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dt+=data_bits;fc+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nE.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 hy=sum(r["stored"]for r in ka)
 total_bytes=main_block+files*file_block+hy+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gq),"main_name_nul":8
  ,"main_comment":8*do,"main_comment_nul":8,"main_crc":32,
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
  directory else dt,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fc,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hm=0 if directory else dt
 if container_mode=="data_only":
  total=hm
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
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0];archive_blocks=files+2
 lc=(oC(0xEA60)+oC(30)+bytes([30,11,1,2,le,0,
  2,0])+oD(0)+oD(0)+oD(total_bytes)+oD(0)+
  oC(0)+oC(0)+bytes([0,0]))
 assert len(lc)==34
 main_crc=oB(lc+gq.encode()+b"\x00"+b"c"*
  do+b"\x00")
 kC=(oC(0xEA60)+oC(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+oD(0)+oD(first["stored"])+
  oD(first["stored"])+oD(oB(first["payload"]))+oC
  (0)+oC(0x20)+oC(0))
 assert len(kC)==34
 file_crc=oB(kC+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,le,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  oB(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lc),tuple(gq.encode()),(0,),tuple(
  oD(main_crc)),tuple(kC),tuple(member_name.encode()),(0,),
  tuple(oD(file_crc)),tuple(oC(0xEA60)+oC(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(nE),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oD(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hy,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,le,file_flags),"trailer_hex":(
  tuple(oC(0xEA60)),tuple(oC(0)),tuple(oD(main_crc))),
  "magic":qV,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,le,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
hK="-lh0-"
def oJ(value):
 return int(value).to_bytes(2,"little")
def oK(value):
 return int(value).to_bytes(4,"little")
def jP(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def eZ(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def pF(seq,method="-lh0-",level=1,fi=None,nx=
 "primary",container_mode="primary",data_mode="wlit",kt=None):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="x"
 elif nx=="long":
  member_name="a"*101
 elif nx=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=nx=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=eZ(fi)
 extra_n=1 if fi else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cj=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 ka=[];dt=0;fc=0;ki=0;decoded=[];ok=True
 qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dt+=data_bits;fc+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nE.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 hy=sum(r["stored"]for r in ka)
 total_bytes=files*header_block+hy+1;rx=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rx*files,"os_id":8*rx*files,"extended_size":16*rx*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dt,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fc,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hm=0 if directory else dt
 if container_mode=="data_only":
  total=hm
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
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0];archive_blocks=files+1
 crc16=jP(first["payload"])
 body=(method.encode()+oK(first["stored"])+oK(first["stored"]
  )+oK(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(oJ(crc16)+b"U"+oJ(len(extended_data)))
 assert len(body)==cj;checksum=sum(body)%256
 lH=(oJ(cj)if level==2 else bytes([
  cj]))
 header_bytes=(lH+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cj,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(lH),(checksum,),tuple(method.encode()),tuple(
  oK(first["stored"])),tuple(member_name.encode()),tuple(oJ(
  crc16)),(0x55,)if level else(),tuple(oJ(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(nE),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hy,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  oJ(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
hG=2;hF=0x1A
def oz(value):
 return int(value).to_bytes(2,"little")
def oA(value):
 return int(value).to_bytes(4,"little")
def jG(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def oQ(seq,method=2,nx="primary",container_mode="primary",
 data_mode="wlit",kt=None):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="x"
 elif nx=="long13":
  member_name="a"*13
 elif nx=="truncated":
  member_name=("a"*101)[:13]
 elif nx=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kB=member_name[:13];rV=13-len(kB)
 directory=nx=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nE=[];ka=[];dt=0
 fc=0;ki=0;decoded=[];ok=True;qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dt+=data_bits;fc+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nE.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 hy=sum(r["stored"]for r in ka)
 total_bytes=files*header_block+hy+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kB)*
  files,"nul_padding":8*rV*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dt,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fc,
  "end_marker":16}
 total=sum(split.values());hm=0 if directory else dt
 if container_mode=="data_only":
  total=hm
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
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0];archive_blocks=files+1
 crc16=jG(first["payload"]);field=kB.encode()+bytes(rV)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+oA(first["stored"])+
  oz(0x0021)+oz(0)+oz(crc16)+oA(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kB,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kB),rV,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(oA(first["stored"
  ])),tuple(oz(0x0021)),tuple(oz(crc16)),tuple(oA(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(nE),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hy,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,rV,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(oz(crc16))),"magic":(
  0x1A,method),"namesize":len(kB),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kB),rV),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
hM=0;ow=0xFDC4A7DC
def oN(value):
 return int(value).to_bytes(2,"little")
def oO(value):
 return int(value).to_bytes(4,"little")
def jX(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def jY(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qT(seq,method=0,nx="primary",container_mode="primary",
 data_mode="wlit",kt=None,do=0,fg=0,
 sB=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="x"
 elif nx=="long13":
  member_name="a"*13
 elif nx=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kB=member_name[:13];rV=13-len(kB);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if do else 0)+(1 if fg else 0)+(1 if
  sB else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nE=[];ka=[];dt=0
 fc=0;ki=0;decoded=[];ok=True;qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dt+=data_bits;fc+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nE.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 hy=sum(r["stored"]for r in ka)
 iC=do+files*(fg+sB)
 total_bytes=archive_block_bytes+do+files*header_block+iC\
  -do+hy
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kB)*files,
  "nul_padding":8*rV*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  iC,"data_bits":0 if directory else dt,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fc}
 total=sum(split.values());hm=0 if directory else dt
 gp=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 kr=tuple(k for k in split if k not in gp and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hm
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gp)
  for k in gp:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in kr)
  for k in kr:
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
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0];archive_blocks=files+1
 crc16=jX(first["payload"]);field=kB.encode()+bytes(rV)
 assert len(field)==13;first_offset=archive_block_bytes+do;offsets=[]
 pos=first_offset
 for r in ka:
  offsets.append(pos);pos+=header_block+sB+fg+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=jX(first["payload"])
 crc32=jY(first["payload"])
 bw=archive_block_bytes if do else 0
 cb=(offsets[0]+header_block+sB if fg else
  0)
 next_offset=offsets[1]if files>1 else 0
 fb=(oO(ow)+oO(first_offset)+oO(0)+
  bytes([2,10])+oO(bw)+oN(do)+
  bytes(12)+bytes(2))
 assert len(fb)==34
 iy=(oO(ow)+oO(next_offset)+oO(offsets[0
  ])+oN(0x0021)+oN(0)+oN(crc16)+oO(first["stored"
  ])+oO(first["stored"])+bytes([2,10,deleted,0])+oO(
  cb)+oN(fg)+field+bytes([sB,0])+
  oO(crc32)+bytes(1))
 assert len(iy)==header_block;header_bytes=fb+iy
 checksum=crc16
 header_vals=(ow,first_offset,0,2,10,bw,
  do,12,ow,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cb,
  fg,kB,sB,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kB),rV,13,method)
 header_hex=(tuple(oO(ow)),tuple(oO(first_offset)),
  tuple(oO(0)),(2,),(10,),tuple(oO(bw)),
  tuple(oN(do)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (oO(ow)),tuple(oO(next_offset)),tuple(oO(
  offsets[0])),tuple(oN(0x0021)),tuple(oN(0)),tuple(oN(
  crc16)),tuple(oO(first["stored"])),tuple(oO(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(oO(cb)),tuple(
  oN(fg)),tuple(field),(sB,),(0,),tuple(oO(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(nE),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hy,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,rV,files)
  ,"trailer_hex":((0,),tuple(field),tuple(oN(crc16))),"magic":(
  ow,),"namesize":len(kB),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kB),rV),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jA=b"PACK"
def oL(value):
 return int(value).to_bytes(4,"little")
def qb(seq,nx="primary",container_mode="primary",data_mode=
 "wlit",kt=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="x"
 elif nx=="long56":
  member_name="a"*56
 elif nx=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kB=member_name[:56];rV=56-len(kB);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 ka=[];dt=0;fc=0;ki=0;decoded=[];ok=True
 qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dt+=data_bits;fc+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nE.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 hy=sum(r["stored"]for r in ka);iC=0
 total_bytes=archive_block_bytes+hy+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kB)*files,"nul_padding":8*rV*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dt,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fc}
 total=sum(split.values());hm=dt
 gp=("magic","directory_offset","directory_length")
 kr=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hm
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gp)
  for k in gp:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kr)
  for k in kr:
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
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0];archive_blocks=files+1
 field=kB.encode()+bytes(rV);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in ka:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in ka:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fb=(jA+oL(dir_offset)+oL(dir_length))
 assert len(fb)==12
 iy=(field+oL(offsets[0])+oL(first["stored"]))
 assert len(iy)==header_block;header_bytes=fb+iy
 header_vals=("PACK",dir_offset,dir_length,kB,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kB),rV,56,0,layout,data_mode)
 header_hex=(tuple(jA),tuple(oL(dir_offset)),tuple(oL
  (dir_length)),tuple(field),tuple(oL(offsets[0])),tuple(oL(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(nE),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hy,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rV,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kB),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kB),rV),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
jC=b"PWAD"
def oM(value):
 return int(value).to_bytes(4,"little")
def qN(seq,nx="primary",la="primary",container_mode=
 "primary",data_mode="wlit",kt=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="X"
 elif nx=="lower":
  member_name="identifi"
 elif nx=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kB=member_name[:8];rV=8-len(kB)
 magic=b"IWAD"if la=="iwad"else jC;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 ka=[];dt=0;fc=0;ki=0;decoded=[];ok=True
 qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dt+=data_bits;fc+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nE.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 hy=sum(r["stored"]for r in ka);iC=0
 total_bytes=archive_block_bytes+hy+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kB)*files,"nul_padding":8*
  rV*files,"extra_entry":0,"data_bits":dt,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fc}
 total=sum(split.values());hm=dt
 gp=("magic","numlumps","infotableofs")
 kr=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hm
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gp)
  for k in gp:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kr)
  for k in kr:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0];archive_blocks=files+1
 field=kB.encode()+bytes(rV);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in ka:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in ka:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fb=(magic+oM(files)+oM(dir_offset))
 assert len(fb)==12
 iy=(oM(offsets[0])+oM(first["stored"])+field)
 assert len(iy)==header_block;header_bytes=fb+iy
 header_vals=(magic.decode(),files,dir_offset,kB,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kB),rV,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(oM(files)),tuple(oM(
  dir_offset)),tuple(oM(offsets[0])),tuple(oM(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(nE),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hy,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rV,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kB),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kB),rV),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dP=b"KenSilverman"
def oG(value):
 return int(value).to_bytes(4,"little")
def pr(seq,nx="primary",qA="primary",container_mode=
 "primary",data_mode="wlit",kt=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="X.DAT"
 elif nx=="lower":
  member_name="identifi.dat"
 elif nx=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kB=member_name[:12];rV=12-len(kB)
 signature=b"kensilverman"if qA=="lower_sig"else dP;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 ka=[];dt=0;fc=0;ki=0;decoded=[];ok=True
 qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dt+=data_bits;fc+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nE.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 hy=sum(r["stored"]for r in ka);iC=0
 total_bytes=archive_block_bytes+hy+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kB)*files
  ,"nul_padding":8*rV*files,"size":32*files,"extra_entry":0,
  "data_bits":dt,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fc}
 total=sum(split.values());hm=dt
 gp=("signature","numfiles");kr=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hm
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gp)
  for k in gp:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kr)
  for k in kr:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0];archive_blocks=files+1
 field=kB.encode()+bytes(rV);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in ka:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in ka:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fb=(signature+oG(files));assert len(fb)==16
 iy=(field+oG(first["stored"]));assert len(iy)==header_block
 header_bytes=fb+iy
 header_vals=(signature.decode(),files,dir_offset,kB,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kB),rV,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oG(files)),tuple(oG(
  dir_offset)),tuple(field),tuple(oG(first["stored"])),tuple(
  oG(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(nE),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hy,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rV,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kB),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kB),rV),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dR=b"DHF"
def oH(value):
 return int(value).to_bytes(4,"little")
def pv(seq,nx="primary",qA="primary",container_mode=
 "primary",data_mode="wlit",kt=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 size=kt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nx=="short":
  member_name="X.DAT"
 elif nx=="lower":
  member_name="identifiers.d"
 elif nx=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kB=member_name[:13];rV=13-len(kB)
 signature=b"dhf"if qA=="lower_sig"else dR;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nE=[]
 ka=[];dt=0;fc=0;ki=0;decoded=[];ok=True
 qd=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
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
  ka.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dt+=data_bits;fc+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nE.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
   elements.append((len(elements)+1,ei,"literal",qd+t+1,1,(x,index[
    x]),charge,ki))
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
  qd+=m
 hy=sum(r["stored"]for r in ka);iC=0
 total_bytes=archive_block_bytes+hy+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kB)*files
  ,"nul_padding":8*rV*files,"size":32*files,"extra_entry":0,
  "data_bits":dt,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fc}
 total=sum(split.values());hm=dt
 gp=("signature","numfiles");kr=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hm
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gp)
  for k in gp:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kr)
  for k in kr:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hm
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ka[0];archive_blocks=files+1
 field=kB.encode()+bytes(rV);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in ka:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in ka:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fb=(signature+oH(files));assert len(fb)==7
 iy=(field+oH(first["stored"]));assert len(iy)==header_block
 header_bytes=fb+iy
 header_vals=(signature.decode(),files,dir_offset,kB,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kB),rV,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oH(files)),tuple(oH(
  dir_offset)),tuple(field),tuple(oH(first["stored"])),tuple(
  oH(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hm,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(nE),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hy,"packed_bytes":hy,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dt,"rep_bits":
  fc,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hy,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rV,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kB),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kB),rV),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
hJ=b"(This file must be converted with BinHex 4.0)"
eQ=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(eQ)==64;assert len(hJ)==45
def jL(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def c8(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def f5(data):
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
def jM(data,qv):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qv and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pw(seq,h4="primary",line_mode="lf",wrap=64,nx=
 "primary",n5="primary",fG="empty",qu="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if nx=="short":
  member_name="X.DAT"
 elif nx=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 n4="BINA"if n5=="bina_muse"else"TEXT"
 rb="MUSE"if n5=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qm=payload if fG=="copy"else b"";name_bytes=member_name.encode()
 kQ=(bytes([len(name_bytes)])+name_bytes+bytes([0])+n4.
  encode()+rb.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qm).to_bytes(4,"big"))
 kM=jL(kQ);o8=jL(payload)
 hr=jL(qm);header=kQ+kM.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+o8.to_bytes(2,"big")+qm+hr.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=kQ+payload+qm
 else:
  binary=(header+payload+o8.to_bytes(2,"big")+qm+hr
   .to_bytes(2,"big"))
 gB=len(binary)
 if qu=="run":
  rle,escaped=f5(binary)
 else:
  rle,escaped=c8(binary)
 nP=len(rle);encoded_chars=(8*nP+5)//6
 qa=encoded_chars*6-8*nP
 acc=int.from_bytes(rle,"big")<<qa if nP else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(eQ[(acc>>shift)&63])
 rn="".join(chars).encode();assert len(rn)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rn[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 kY=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=hJ
 if h4 in("no_banner","banner_excluded"):
  h5=b"";h3=0;ep=0
 elif h4=="banner_no_lf":
  h5=banner;h3=8*len(banner);ep=0
 else:
  h5=banner+eol;h3=8*len(banner);ep=8*len(eol)
 if h4=="colons_lfs_excluded":
  text=banner+rn
  split={"banner":h3,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(h5+b":"+body+b":"+eol)
  split={"banner":h3,"banner_lf":ep,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*kY,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if h4 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if h4=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif h4=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if h4!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rn:
   ok=False
  rev={c:i for i,c in enumerate(eQ)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qa and value&((1<<qa)-1):
   ok=False
  qt=(value>>qa).to_bytes(nP,"big")if nP else b""
  if qt!=rle:
   ok=False
  ih=jM(qt,qu=="run")
  if ih!=binary:
   ok=False
  if container_mode=="no_header":
   fork=ih[:data_bytes]if ih else b""
   rest=ih[data_bytes:]if ih else b""
   if len(rest)!=4+len(qm):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=o8:
    ok=False
   elif rest[2:2+len(qm)]!=qm:
    ok=False
   elif int.from_bytes(rest[2+len(qm):],"big")!=hr:
    ok=False
  elif container_mode=="no_crcs":
   fork=ih[len(kQ):len(kQ)+data_bytes]if ih else b""
   if ih[:len(kQ)]!=kQ:
    ok=False
  else:
   if ih[:len(header)]!=header:
    ok=False
   fork=ih[len(header):len(header)+data_bytes]if ih else b""
   tail=ih[len(header)+data_bytes:]if ih else b""
   if len(tail)!=4+len(qm):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=o8:
    ok=False
   elif tail[2:2+len(qm)]!=qm:
    ok=False
   elif int.from_bytes(tail[2+len(qm):],"big")!=hr:
    ok=False
   if jL(kQ)!=kM:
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
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(hJ.decode(),member_name,0,n4,rb,0,
  data_bytes,len(qm),kM,o8,hr,gB,
  nP,escaped,encoded_chars,kY,qa,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(n4.encode()),tuple(rb.
  encode()),tuple(kM.to_bytes(2,"big")),tuple(o8.to_bytes(2
  ,"big")),tuple(hr.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qm)),("encoded_chars",encoded_chars),("lines"
  ,kY))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":nE,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*nP,"packed_bytes":nP,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":iQ,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gB,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gB,"archive_pad_bytes":qa,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(kM,o8,
  hr,escaped),"trailer_hex":(tuple(kM.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(hJ.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  kY,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rn}
def b7(data,oh):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oh=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def b6(chars,oh):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oh=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qM(seq,nF="644",nx="primary",line_mode="lf",
 oh="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if nx=="short":
  member_name="X.DAT"
 elif nx=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nF;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iS=f"begin {perm} {member_name}";iR=iS.encode()+eol
 og=b"`"if oh=="backtick"else b" ";zero_line=og+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lr=len(chunks);ff=[];mU=0;space_count=0;kl=[]
 for chunk in chunks:
  enc,pad,spaces=b7(chunk,oh);mU+=pad
  space_count+=spaces;ff.append(enc)
  if container_mode=="length_excluded":
   kl.append(enc)
  else:
   kl.append(bytes([32+len(chunk)])+enc)
 rn=b"".join(ff);encoded_chars=len(rn)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 pZ=container_mode in("no_header_end","header_end_excluded")
 kI=b""if pZ else iR;kJ=b""if pZ else end_line
 body=b"".join(line+eol for line in kl)
 text=kI+body+zero_line+kJ
 split={"header":0 if pZ else 8*len(iS),"header_lf":0 if
  pZ else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lr,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lr,"zero_line":8*len(zero_line),
  "end_line":0 if pZ else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hl=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=og:
    length=raw[0]-32;rm=4*((length+2)//3)
    j8=b6(raw[1:1+rm],oh)
    if j8 is None or length<1:
     ok=False
     break
    parts.append(j8[:length]);raw=raw[1+rm:]
   if raw!=og:
    ok=False
   hl=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=og:
    ok=False;dr=lines
   else:
    dr=lines[:-1]
   if len(dr)!=lr:
    ok=False
   parts=[]
   for line in dr:
    if container_mode=="length_excluded":
     j8=b6(line,oh)
     if j8 is None:
      ok=False;j8=b""
     parts.append(j8)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     j8=b6(line[1:],oh)
     if j8 is None:
      ok=False;j8=b""
     parts.append(j8[:length])
   hl=b"".join(parts)
   if container_mode=="length_excluded":
    hl=hl[:data_bytes]
  if hl!=payload:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"uue",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,int(perm),oh,chunk_size,
  data_bytes,lr,len(iR),encoded_chars,mU,byte_pad
  ,len(text),lr,lr,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iS.encode()),tuple(og),tuple(b"end"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("chunks",
  lr),("encoded_chars",encoded_chars),("length_chars",lr)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nE,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mU,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mU,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mU,"archive_pad_bytes":mU,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lr,encoded_chars,mU,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"crc32":0,
  "archive_block_bytes":len(iR)+len(zero_line)+len(end_line),
  "dir_offset":len(iR),"dir_length":lr,"offsets":(len(
  iR),),"header_bytes":iR,"uue_text":text,"uue_data":
  payload,"uue_encoded":rn}
fT=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def b9(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];ju=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    ju+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(fT[group])
 return bytes(out),pad,ju
def b8(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in fT:
    group=fT.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qP(seq,nF="644",nx="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if nx=="short":
  member_name="X.DAT"
 elif nx=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nF;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iS=f"begin {perm} {member_name}";iR=iS.encode()+eol
 og=b" "if alphabet_mode=="uue"else b"+";zero_line=og+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lr=len(chunks);ff=[];mU=0;zero_count=0;kl=[]
 for chunk in chunks:
  enc,pad,zeros=b9(chunk,alphabet_mode);mU+=pad
  zero_count+=zeros;ff.append(enc)
  if container_mode=="length_excluded":
   kl.append(enc)
  else:
   if alphabet_mode=="uue":
    iW=bytes([32+len(chunk)])
   else:
    iW=fT[len(chunk):len(chunk)+1]
   kl.append(iW+enc)
 rn=b"".join(ff);encoded_chars=len(rn)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 pZ=container_mode in("no_header_end","header_end_excluded")
 kI=b""if pZ else iR;kJ=b""if pZ else end_line
 body=b"".join(line+eol for line in kl)
 text=kI+body+zero_line+kJ
 split={"header":0 if pZ else 8*len(iS),"header_lf":0 if
  pZ else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lr,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lr,"zero_line":8*len(zero_line),
  "end_line":0 if pZ else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hl=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=og:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in fT:
     length=fT.index(raw[0])
    else:
     length= -1
    rm=4*((length+2)//3)
    j8=b8(raw[1:1+rm],alphabet_mode)
    if j8 is None or length<1:
     ok=False
     break
    parts.append(j8[:length]);raw=raw[1+rm:]
   if raw!=og:
    ok=False
   hl=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=og:
    ok=False;dr=lines
   else:
    dr=lines[:-1]
   if len(dr)!=lr:
    ok=False
   parts=[]
   for line in dr:
    if container_mode=="length_excluded":
     j8=b8(line,alphabet_mode)
     if j8 is None:
      ok=False;j8=b""
     parts.append(j8)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in fT:
      length=fT.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     j8=b8(line[1:],alphabet_mode)
     if j8 is None:
      ok=False;j8=b""
     parts.append(j8[:length])
   hl=b"".join(parts)
   if container_mode=="length_excluded":
    hl=hl[:data_bytes]
  if hl!=payload:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"xxe",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lr,len(iR),encoded_chars,mU,byte_pad
  ,len(text),lr,lr,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iS.encode()),tuple(og),tuple(b"end"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("chunks",
  lr),("encoded_chars",encoded_chars),("length_chars",lr)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nE,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mU,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mU,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mU,"archive_pad_bytes":mU,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lr,encoded_chars,mU,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"crc32":0,
  "archive_block_bytes":len(iR)+len(zero_line)+len(end_line),
  "dir_offset":len(iR),"dir_length":lr,"offsets":(len(
  iR),),"header_bytes":iR,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rn,"xxe_alphabet":fT}
def go(payload,line_size,iA,container_mode):
 o4={0,10,13,61}
 if iA=="tab":
  o4=o4|{9}
 emitted=bytearray();n7=0;rr=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;oS=len(emitted)%line_size==0
  kZ=(oS and c in(32,46)and iA!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);n7+=1
  elif c in o4 or kZ:
   emitted.append(61);emitted.append((c+64)%256);rr+=1
   if kZ and c not in o4:
    line_start_escapes+=1
  else:
   emitted.append(c);n7+=1
 return(bytes(emitted),n7,rr,line_start_escapes)
def bk(emitted,container_mode):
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
def od(seq,line_size=128,nx="primary",line_mode="crlf",
 iA="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=ge(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mm(v))if v else 0
 if nx=="short":
  member_name="X.DAT"
 elif nx=="lower":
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
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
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
  iS=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  iS=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 iL=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  iL+=f" pcrc32={crc32:08x}"
 iR=iS.encode()+eol;iK=iL.encode()+eol
 emitted,n7,rr,line_start_escapes=go(payload,
  line_size,iA,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"unescaped_bytes":8*n7,
  "escape_introducers":8*(rr-line_start_escapes),"escaped_bytes":8*(
  rr-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*nz,"footer":0 if pZ else 8
  *len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   if f"size={data_bytes}"not in iS:
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   if f"crc32={crc32:08x}"not in iL:
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;nM=len(emitted)
   while nM>0:
    take=min(line_size,nM);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);nM-=take
   if pos!=len(raw):
    ok=False
   gU=b"".join(parts)
  elif not eol:
   gU=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gU=b"".join(rows)
  if gU!=emitted:
   ok=False
  hl=bk(gU,container_mode)
  if hl is None:
   ok=False;hl=b""
  if hl!=payload:
   ok=False
  if binascii.crc32(hl)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"yenc",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,iA,line_size,
  data_bytes,nz,len(iR),len(emitted),rr,byte_pad,len
  (text),n7,nz,len(emitted),len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"=yend"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("emitted_bytes",len(emitted)),("escape_count",rr),(
  "text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rr,"archive_pad_bytes":rr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(emitted),rr,
  line_start_escapes),"trailer_hex":(tuple(iK),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(iR),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(iR),
  "main_block":len(iR),"file_block":len(iR),"crc32":
  crc32,"archive_block_bytes":len(iR)+len(iK),
  "dir_offset":len(iR),"dir_length":nz,"offsets":(len(
  iR),),"header_bytes":iR,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
ot=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
ou=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def d4(payload,alphabet_mode,hk,container_mode):
 alphabet=ou if alphabet_mode=="urlsafe"else ot;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kj=len(chars);lx=(-kj)%4
 if hk=="none"or container_mode=="padding_excluded":
  nB=0
 else:
  nB=lx
 rn=("".join(chars)+"="*nB).encode()
 return rn,kj,nB
def aX(rn,alphabet_mode):
 alphabet=ou if alphabet_mode=="urlsafe"else ot
 try:
  text=rn.decode("ascii")
 except Exception:
  return None
 qC=text.rstrip("=");nB=len(text)-len(qC)
 if nB>2 or"="in qC:
  return None
 if nB and len(text)%4:
  return None
 if len(qC)%4==1:
  return None
 if any(c not in alphabet for c in qC):
  return None
 padded=qC+"="*((-len(qC))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def ib(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,nB=d4(payload,alphabet_mode,
  hk,container_mode)
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"encoded_data_chars":8*kj,
  "padding_chars":8*nB,"encoded_line_crlfs":8*len(eol)*nz,
  "footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=aX(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"base64",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,len(rn),len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("padding_count",nB),(
  "text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"base64_text":text,"base64_data":payload,"base64_encoded":
  rn}
oq=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oo=("0123456789ABCDEFGHIJKLMNOPQRSTUV");l0={0:0,1:2,2:4,3:5,4:7,5:8}
op={0:0,2:6,4:4,5:3,7:1}
def dX(payload,alphabet_mode,hk,container_mode):
 alphabet=oo if alphabet_mode=="hex"else oq;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=l0[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kj=len(chars);lx=(-kj)%8
 if hk=="none"or container_mode=="padding_excluded":
  nB=0
 else:
  nB=lx
 rn=("".join(chars)+"="*nB).encode()
 return rn,kj,nB
def aT(rn,alphabet_mode):
 alphabet=oo if alphabet_mode=="hex"else oq
 try:
  text=rn.decode("ascii").upper()
 except Exception:
  return None
 qC=text.rstrip("=");nB=len(text)-len(qC)
 if"="in qC:
  return None
 rem=len(qC)%8
 if rem not in op:
  return None
 if nB and(len(text)%8 or nB!=op[rem]):
  return None
 if any(c not in alphabet for c in qC):
  return None
 padded=qC+"="*((-len(qC))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def h7(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,nB=dX(payload,alphabet_mode,
  hk,container_mode)
 if label_mode=="lower_encoded":
  rn=rn.lower()
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"encoded_data_chars":8*kj,
  "padding_chars":8*nB,"encoded_line_crlfs":8*len(eol)*nz,
  "footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=aT(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"base32",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,len(rn),len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("padding_count",nB),(
  "text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"base32_text":text,"base32_data":payload,"base32_encoded":
  rn}
_B16="0123456789ABCDEF";jw="0123456789abcdef"
def dW(payload,alphabet_mode,hk,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rn="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rn=" ".join(pairs)
 elif alphabet_mode=="colon":
  rn=":".join(pairs)
 elif alphabet_mode=="0x":
  rn="".join("0x"+p for p in pairs)
 else:
  rn="".join(pairs)
 raw=rn.encode()
 return raw,len(raw),0
def aS(rn,alphabet_mode):
 try:
  text=rn.decode("ascii")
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
 alphabet=jw if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def h6(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,nB=dW(payload,alphabet_mode,
  hk,container_mode)
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"encoded_data_chars":8*kj,
  "padding_chars":8*nB,"encoded_line_crlfs":8*len(eol)*nz,
  "footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=aS(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"base16",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,len(rn),len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("padding_count",nB),(
  "text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"base16_text":text,"base16_data":payload,"base16_encoded":
  rn}
def d6(payload,alphabet_mode):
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
def d5(payload,alphabet_mode,hk,container_mode):
 groups=d6(payload,alphabet_mode)
 if alphabet_mode=="space":
  rn=b" ".join(groups)
 else:
  rn=b"".join(groups)
 return rn,len(rn),0
def aY(rn,alphabet_mode):
 try:
  text=rn.decode("ascii")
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
   if d6(raw,"primary")[0].decode()!=group:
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
def ic(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  iS="<~";iL="~>"
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,nB=d5(payload,alphabet_mode,
  hk,container_mode)
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"encoded_data_chars":8*kj,
  "padding_chars":8*nB,"encoded_line_crlfs":8*len(eol)*nz,
  "footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=aY(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"base85",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,len(rn),len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("padding_count",nB),(
  "text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"base85_text":text,"base85_data":payload,"base85_encoded":
  rn}
os=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
hH=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
hI=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cr(alphabet_mode):
 if alphabet_mode=="flickr":
  return hH
 if alphabet_mode=="ripple":
  return hI
 return os
def dZ(payload,alphabet_mode,hk,container_mode):
 alpha=cr(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jl="".join(reversed(digits));rn=alpha[0]*zeros+jl
 if alphabet_mode=="space":
  groups=[rn[i:i+8]for i in range(0,len(rn),8)];rn=" ".join(groups)
 raw=rn.encode()
 return raw,len(raw)-zeros,zeros
def aV(rn,alphabet_mode):
 try:
  text=rn.decode("ascii")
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
 alpha=cr(alphabet_mode)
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
def h9(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,nB=dZ(payload,alphabet_mode,
  hk,container_mode)
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"encoded_data_chars":8*kj,
  "padding_chars":8*nB,"encoded_line_crlfs":8*len(eol)*nz,
  "footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=aV(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"base58",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,len(rn),len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("padding_count",nB),(
  "text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"base58_text":text,"base58_data":payload,"base58_encoded":
  rn}
fV=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
jz=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
jy=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def ct(alphabet_mode):
 if alphabet_mode=="upper":
  return jz
 if alphabet_mode=="lower":
  return jy
 return fV
def d0(payload,alphabet_mode,hk,container_mode):
 alpha=ct(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jl="".join(reversed(digits));rn=alpha[0]*zeros+jl
 if alphabet_mode=="space":
  groups=[rn[i:i+8]for i in range(0,len(rn),8)];rn=" ".join(groups)
 raw=rn.encode()
 return raw,len(raw)-zeros,zeros
def aW(rn,alphabet_mode):
 try:
  text=rn.decode("ascii")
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
 alpha=ct(alphabet_mode)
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
def ia(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,nB=d0(payload,alphabet_mode,
  hk,container_mode)
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"encoded_data_chars":8*kj,
  "padding_chars":8*nB,"encoded_line_crlfs":8*len(eol)*nz,
  "footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=aW(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"base62",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,len(rn),len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("padding_count",nB),(
  "text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"base62_text":text,"base62_data":payload,"base62_encoded":
  rn}
jx=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def dY(payload,alphabet_mode,hk,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jx[d]for d in digits);i+=2
 kK=len(chars);hv=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jx[d]for d in digits);hv=2
 rn="".join(chars)
 if alphabet_mode=="space":
  groups=[rn[j:j+8]for j in range(0,len(rn),8)];rn=" ".join(groups)
  if groups:
   kK+=len(groups)-1
 raw=rn.encode()
 return raw,kK,hv
def aU(rn,alphabet_mode):
 try:
  text=rn.decode("ascii")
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
 if any(c not in jx for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jx.index(c)for c in text];raw=bytearray()
 pq=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pq,3):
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
def h8(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,nB=dY(payload,alphabet_mode,
  hk,container_mode)
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"full_pair_chars":8*kj,
  "final_single_byte_chars":8*nB,"encoded_line_crlfs":8*len(eol)*
  nz,"footer":0 if pZ else 8*len(iL),"footer_crlf":
  0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=aU(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"base45",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,rn.count(b" "),len(iK),len
  (iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("final_single_byte_chars",
  nB),("space_chars",rn.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"base45_text":text,"space_chars":rn.count(b" "),
  "base45_data":payload,"base45_encoded":rn}
jD=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def hY(payload,alphabet_mode,hk,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 nB=(-len(data))%4;padded=data+bytes(nB);chars=[]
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
  chars.extend(jD[d]for d in digits)
 rn="".join(chars)
 if alphabet_mode=="space":
  groups=[rn[j:j+8]for j in range(0,len(rn),8)];rn=" ".join(groups)
 raw=rn.encode()
 return raw,len(raw),nB
def bv(rn,alphabet_mode):
 try:
  text=rn.decode("ascii")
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
 if any(c not in jD for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[jD.index(c)for c in text];raw=bytearray()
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
def qR(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,nB=hY(payload,alphabet_mode,
  hk,container_mode)
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"encoded_chars":8*kj,
  "encoded_line_crlfs":8*len(eol)*nz,"footer":0 if pZ else 8
  *len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=bv(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)<ku:
   ok=False
  if any(hl[ku:]):
   ok=False
  hl=hl[:ku]
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"z85",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,rn.count(b" "),len(iK),len
  (iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("zero_pad_bytes",nB),
  ("space_chars",rn.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"z85_text":text,"space_chars":rn.count(b" "),
  "z85_data":payload,"z85_encoded":rn}
eO=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def eR(mode):
 if mode=="rev_alpha":
  return eO[::-1]
 return eO
def bA(data,mode):
 alpha=eR(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def d7(payload,alphabet_mode,hk,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rn,stats=bA(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rn[j:j+8]for j in range(0,len(rn),8)];rn=" ".join(groups)
 raw=rn.encode()
 return raw,len(raw),stats
def aZ(rn,alphabet_mode):
 try:
  text=rn.decode("ascii")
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
 alpha=eR(alphabet_mode)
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
 back=bytes(raw);again,_stats=bA(back,alphabet_mode)
 if again!=text:
  return None
 return back
def ie(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats=d7(payload,alphabet_mode,
  hk,container_mode)
 (q4,q5,pair_count,final_n,final_b,nB)=stats
 if line_size:
  lines=[rn[i:i+line_size]for i in range(0,len(rn),line_size)]
 else:
  lines=[rn]if rn else[]
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=b"".join(line+eol for line in lines)
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"encoded_chars":8*kj,
  "encoded_line_crlfs":8*len(eol)*nz,"footer":0 if pZ else 8
  *len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  if not eol:
   gV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nz:
    ok=False
   gV=b"".join(rows)
  if gV!=rn:
   ok=False
  hl=aZ(gV,alphabet_mode)
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"base91",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),len(rn),nB,byte_pad,
  len(text),kj,nz,rn.count(b" "),len(iK),len
  (iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",len(rn)),("final_flush_chars",
  nB),("space_chars",rn.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",q4),("chunk14_count",q5),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,len(rn),nB,kj)
  ,"trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"base91_text":text,"space_chars":rn.count(b" "),
  "base91_data":payload,"base91_encoded":rn}
def hU(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=hU(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def l8(data,i,cur,limit,mode):
 b=data[i];ln=hU(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def eg(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=l8(data,i,len(cur),limit,mode)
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
def jS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eg(data,alphabet_mode,line_size,eol)
def dc(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(na):
   return None
  o1=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    q9=row[:-1]
   else:
    q9=row
   if q9[-1:]in(b" ",b"\t"):
    return None
   o1.append(q9)
 else:
  o1=[];pos=0
  for j,ln in enumerate(na):
   q9=body[pos:pos+ln]
   if len(q9)!=ln:
    return None
   pos+=ln
   if j<len(na)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if q9[-1:]in(b" ",b"\t"):
    return None
   o1.append(q9)
  if pos!=len(body):
   return None
 if[len(c)for c in o1]!=na:
  return None
 text=b"".join(o1)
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
 back=bytes(out);again,_c,_s,_l=eg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def r6(seq,line_size=76,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=jS(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"literal_chars":8*nd,"escaped_triplets"
  :24*mO,"literal_space_tab":8*iY,"escaped_space_tab":24*
  iB,"soft_breaks":8*nB,"soft_break_crlfs":8*len(eol)*
  nB,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ
  else 8*len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=dc(gV,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"qp",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("soft_breaks",nB),(
  "literal_space_tab",iY),("text_bytes",len(text)),(
  "literal_count",nd),("escaped_count",mO),(
  "escaped_space_tab",iB),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"qp_text":text,"space_chars":iY,"qp_data":payload,
  "qp_encoded":rn}
jB=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
ov=set(b"!$&'()*+,;=")
def f9(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jB:
  return True
 if mode=="subdelims"and byte in ov:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def jR(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if f9(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def db(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=jR(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 nB=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],nB,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return db(data,alphabet_mode,line_size,eol)
def cB(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(na):
   return None
  o1=rows
 else:
  o1=[];pos=0
  for ln in na:
   q9=body[pos:pos+ln]
   if len(q9)!=ln:
    return None
   pos+=ln;o1.append(q9)
  if pos!=len(body):
   return None
 if[len(c)for c in o1]!=na:
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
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
  elif f9(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=db(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qc(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=hT(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"literal_chars":8*nd,"percent_triplets"
  :24*mO,"line_crlfs":8*len(eol)*nB,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if pZ else 8*len(iL),
  "footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=cB(gV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1)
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"pct",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "space_count",iY),("text_bytes",len(text)),("literal_count",
  nd),("escaped_count",mO),("plus_count",iB),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"pct_text":text,"space_chars":iY,"pct_data":
  payload,"pct_encoded":rn}
def gc(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gb(data,mode):
 offset=gc(mode)
 return"".join(chr(offset+byte)for byte in data)
def ef(data,mode):
 mapped=gb(data,mode)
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
def cC(data,mode,line_size,eol):
 raw=ef(data,mode);mapped=gb(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);p2=len(mapped)-basic
 rz=raw.count(b"-");gX=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,p2,rz,gX,nB,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def ga(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cC(data,alphabet_mode,line_size,eol)
def bZ(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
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
 offset=gc(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cC(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nH(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=ga(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"punycode_body_chars":8*(kj-
  iY),"delimiter_hyphens":8*iY,"line_crlfs":8*len(eol)*
  nB,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ
  else 8*len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=bZ(gV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"puny",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "delimiter_hyphens",iY),("text_bytes",len(text)),(
  "basic_count",nd),("nonbasic_count",mO),(
  "first_hyphen_pos",iB),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"puny_text":text,"hyphen_chars":iY,"puny_data":
  payload,"puny_encoded":rn}
def gn(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gm(data,mode):
 offset=gn(mode)
 return"".join(chr(offset+byte)for byte in data)
qW=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gj(ch,mode):
 if mode=="optional":
  return ch in qW
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gl(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in qW:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in qW and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def em(data,mode):
 mapped=gm(data,mode)
 if mode=="optional":
  return gl(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def jW(raw,mode):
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
def cJ(data,mode,line_size,eol):
 raw=em(data,mode);mapped=gm(data,mode)
 direct=sum(1 for ch in mapped if gj(ch,mode));sm=len(mapped)-direct
 starts,terms=jW(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sm,len(starts),starts[0]if starts else-1,nB,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gk(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cJ(data,alphabet_mode,line_size,eol)
def b5(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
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
 offset=gn(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cJ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n8(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=gk(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"utf7_body_chars":8*(kj-iY-
  lL),"shift_starts":8*iY,"shift_terminators":8*
  lL,"line_crlfs":8*len(eol)*nB,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pZ else 8*len(iL),
  "footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=b5(gV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"utf7",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "shift_starts",iY),("text_bytes",len(text)),("direct_count",
  nd),("shifted_count",mO),("first_shift_pos",iB),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",lL),("shift_start_positions",nW),(
  "shift_terminator_positions",qH))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"utf7_text":text,"shift_chars":iY,"utf7_data":
  payload,"utf7_encoded":rn}
def gi(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gh(byte,mode):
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
def el(data,mode):
 return"".join(gh(byte,mode)for byte in data).encode("ascii")
def jV(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;mY=0;i=0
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
    mY+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 me=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-me-u_count-mY
 return(me,u_count,esc,first,mY,tuple(dist),other)
def cI(data,mode,line_size,eol):
 raw=el(data,mode)
 (me,u_count,esc,first,mY,dist,other)=jV(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(me,u_count,esc,first,nB,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mY,
  dist,other)
 return body,encoded_chars,stats,lines
def gg(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cI(data,alphabet_mode,line_size,eol)
def b4(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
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
 back=bytes(out);again,_c,_s,_l=cI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n6(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=gg(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"backslash_chars":8*nd,"u_chars":8*
  mO,"hex_digit_chars":8*lL,"other_body_chars":8*qH,
  "line_crlfs":8*len(eol)*nB,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=b4(gV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"uesc",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("backslash_count"
  ,nd),("u_count",mO),("first_escape_pos",iB),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lL),("hex_digit_distribution",nW),(
  "other_body_chars",qH))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"uesc_text":text,"escape_chars":iY,"uesc_data":
  payload,"uesc_encoded":rn}
def f3(byte,mode):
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
def ec(data,mode):
 return"".join(f3(byte,mode)for byte in data).encode("ascii")
def eX(mode):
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
def jK(raw,mode):
 dist=[0]*16;ent=0;first= -1;mY=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=eX(mode);i=0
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
     mY+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-mY-semi
 return(amp,hash_count,ent,first,mY,tuple(dist),other,x_count,semi
  )
def cy(data,mode,line_size,eol):
 raw=ec(data,mode)
 (amp,hash_count,ent,first,mY,dist,other,x_count,semi)=jK(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,nB,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mY,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def f2(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cy(data,alphabet_mode,line_size,eol)
def bX(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eX(mode)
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
 back=bytes(out);again,_c,_s,_l=cy(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mX(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=f2(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,x_count,
  lE)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"ampersand_chars":8*nd,"hash_chars":8*
  mO,"x_chars":8*x_count,"hex_digit_chars":8*lL,
  "semicolon_chars":8*lE,"other_body_chars":8*qH,
  "line_crlfs":8*len(eol)*nB,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=bX(gV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"hent",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "entity_count",iY),("text_bytes",len(text)),("ampersand_count"
  ,nd),("hash_count",mO),("first_entity_pos",iB),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lL),("hex_digit_distribution",nW),(
  "other_body_chars",qH),("x_count",x_count),("semicolon_count",
  lE),("body_chars",kj))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"hent_text":text,"entity_chars":iY,"hent_data":
  payload,"hent_encoded":rn}
def hO(byte,mode):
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
def eS(data,mode):
 return"".join(hO(byte,mode)for byte in data).encode("ascii")
def f1(mode):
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
def l4(raw,mode):
 dist=[0]*16;ent=0;first= -1;mY=0;me=0;rE=0;space=0
 pat=f1(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);me+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));rE+=lead
   for c in digits:
    mY+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-me-mY-space
 return(me,rE,ent,first,mY,tuple(dist),other,space,
  mY-rE)
def cZ(data,mode,line_size,eol):
 raw=eS(data,mode)
 (me,rE,ent,first,mY,dist,other,space,qn)=l4(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(me,rE,ent,first,nB,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mY,
  dist,other,space,qn)
 return body,encoded_chars,stats,lines
def hN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cZ(data,alphabet_mode,line_size,eol)
def cv(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f1(mode)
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
 back=bytes(out);again,_c,_s,_l=cZ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o5(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=hN(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,x_count,
  lE)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"backslash_chars":8*nd,
  "leading_zero_hex_digit_chars":8*mO,"other_hex_digit_chars":8*
  lE,"space_chars":8*x_count,"other_body_chars":8*qH,
  "line_crlfs":8*len(eol)*nB,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=cv(gV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"css",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("backslash_count"
  ,nd),("leading_zero_hex_digit_count",mO),(
  "first_escape_pos",iB),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lL),(
  "hex_digit_distribution",nW),("other_body_chars",qH),(
  "space_count",x_count),("other_hex_digit_count",lE),(
  "body_chars",kj))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"css_text":text,"escape_chars":iY,"css_data":
  payload,"css_encoded":rn}
def jO(byte,mode):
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
def f6(data,mode):
 return"".join(jO(byte,mode)for byte in data).encode("ascii")
def hR(mode):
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
def oI(raw,mode):
 dist=[0]*16;ent=0;first= -1;mY=0;me=0;u_count=0;brace=0;mQ=0
 pat=hR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);me+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mQ+=1
   for c in digits:
    mY+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-me-u_count-brace-mY
 return(me,u_count,ent,first,mY,tuple(dist),other,brace,
  mQ)
def ed(data,mode,line_size,eol):
 raw=f6(data,mode)
 (me,u_count,ent,first,mY,dist,other,brace,mQ)=oI(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(me,u_count,ent,first,nB,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mY,
  dist,other,brace,mQ)
 return body,encoded_chars,stats,lines
def jN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ed(data,alphabet_mode,line_size,eol)
def c9(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hR(mode)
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
 back=bytes(out);again,_c,_s,_l=ed(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rC(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=jN(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,x_count,
  lE)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"backslash_chars":8*nd,"u_chars":8*
  mO,"brace_chars":8*x_count,"hex_digit_chars":8*lL,
  "other_body_chars":8*qH,"line_crlfs":8*len(eol)*nB,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ else 8*
  len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=c9(gV,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"js",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("backslash_count"
  ,nd),("u_count",mO),("first_escape_pos",iB),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lL),("hex_digit_distribution",nW),(
  "other_body_chars",qH),("brace_count",x_count),(
  "first_hex_digit_one_count",lE),("body_chars",kj))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"js_text":text,"escape_chars":iY,"js_data":payload
  ,"js_encoded":rn}
def e4(byte,mode):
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
def di(data,mode):
 return"".join(e4(byte,mode)for byte in data).encode("ascii")
def ej(mode):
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
def hV(raw,mode):
 dist=[0]*16;ent=0;first= -1;mY=0;me=0;x_count=0;brace=0;mQ=0
 pat=ej(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);me+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mQ+=1
   for c in digits:
    mY+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-me-x_count-brace-mY
 return(me,x_count,ent,first,mY,tuple(dist),other,brace,
  mQ)
def b1(data,mode,line_size,eol):
 raw=di(data,mode)
 (me,x_count,ent,first,mY,dist,other,brace,mQ)=hV(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(me,x_count,ent,first,nB,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mY,
  dist,other,brace,mQ)
 return body,encoded_chars,stats,lines
def e3(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b1(data,alphabet_mode,line_size,eol)
def bM(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ej(mode)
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
 back=bytes(out);again,_c,_s,_l=b1(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lB(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=e3(payload,alphabet_mode,
  line_size,eol)
 (nd,mO,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,x_count,
  lE)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"backslash_chars":8*nd,"x_chars":8*
  mO,"brace_chars":8*x_count,"hex_digit_chars":8*lL,
  "other_body_chars":8*qH,"line_crlfs":8*len(eol)*nB,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ else 8*
  len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=bM(gV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"regex",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("backslash_count"
  ,nd),("x_count",mO),("first_escape_pos",iB),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lL),("hex_digit_distribution",nW),(
  "other_body_chars",qH),("brace_count",x_count),(
  "first_hex_digit_one_count",lE),("body_chars",kj))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"regex_text":text,"escape_chars":iY,"regex_data":
  payload,"regex_encoded":rn}
dS={}
def qU(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def fU(packed_bytes,n,coder="lzma2",nx="identifiers",bcj
 =False,iD=False,files=1,folders=None,fp=None,
 gY=None):
 if folders is None:
  folders=1;fp=[packed_bytes];gY=[n]
 pack=(1+qU(0)+qU(folders)+1+sum(qU(x)for x in
  fp)+1+1+4*folders+1)
 if coder=="lzma1":
  gJ=1+3+qU(5)+5
 elif coder=="copy":
  gJ=1+1
 else:
  gJ=1+1+qU(1)+1
 if bcj:
  gJ+=1+4
 unpack=(1+1+qU(folders)+1+folders*(qU(2 if bcj else 1)+
  gJ)+1+sum(qU(x)for x in gY)+(qU(n)if bcj
  else 0)+1+1+4*folders+1)
 if nx=="none":
  name_prop=0;name_bytes=0
 elif nx=="x":
  name_bytes=4;name_prop=1+qU(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+qU(1+24*files)+1+24*files
 kD=(1+qU(files)+name_prop+(32 if iD else 0)+1)
 total=1+1+pack+unpack+1+kD+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":kD,
  "name_bytes":name_bytes,"name_prop":name_prop}
def ji(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jp=False,qk=4,coder="lzma2",
 container_mode="primary",nx="identifiers",solid=None,bcj=False,
 iD=False):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 wlit=max(1,mm(v))if v else 0
 mH=chunk_size if coder=="lzma2"else max(1,n)
 kb=[seq[i:i+mH]for i in range(0,n,mH)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;cT=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;dA=0;hj=0
 packed_bits=0;ki=0;decoded=[];ok=True;fp=[]
 for ci,chunk in enumerate(kb):
  base=ci*mH;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;iQ=0;counts["uncompressed_chunk"]+=1
   ki+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ki))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hj+=pad;packed_bits+=payload+pad
   fp.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,iQ,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=jQ(chunk,i,window,max_len,overlap,jp)
   gT=ell<min_match
   if lazy and not gT and i+1<m:
    pg,_dn=jQ(chunk,i+1,window,max_len,overlap,jp)
    if pg>=ell+1:
     gT=True
   if gT:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qk>0 else[];tokens=[];lM=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pD=mm(ell)
    if qk>0 and arg in ring:
     slot=ring.index(arg);charge=4+pD;tkind="rep_match"
    else:
     slot= -1;charge=20+pD;tkind="explicit_match"
    if qk>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qk:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lM+=charge
  if coder=="lzma1":
   choice="lzma";iQ=0;payload=lM+32;pad=(-payload)%8;sj=0
   reset="lzma1"
  else:
   g9=lM+32;pP=(-g9)%8;eM=m*wlit
   lP=(-eM)%8
   if 48+g9+pP<=24+eM+lP:
    choice="lzma"
   else:
    choice="uncompressed"
   sj=(24+eM+lP-(48+g9+pP))
   if choice=="lzma":
    iQ=48;payload=g9;pad=pP;reset="dict+state+props"
   else:
    iQ=24;payload=eM;pad=lP;reset="uncompressed"
    sj= -sj
  chunk_headers+=iQ;hj+=pad;packed_bits+=iQ+payload+pad
  fp.append((iQ+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iQ,payload,pad,sj))
  if choice=="lzma":
   cT+=lM;dA+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    ki+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ki))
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
   uncomp_bits+=payload;ki+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ki))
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
 if solid=="nonsolid"and len(kb)>1:
  end_control=8*len(kb)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=fU(packed_bytes,n,coder=coder,nx=nx,bcj=
   bcj,iD=iD,files=files,folders=len(kb)or 1,
   fp=fp or[0],gY=[len(c)for c in
   kb]or[0])
 else:
  meta=fU(packed_bytes,n,coder=coder,nx=nx,bcj=
   bcj,iD=iD,files=files)
 signature=256;fz=8*meta["bytes"]
 if container_mode=="encoded_header":
  rw=meta["bytes"];ft=24+8*rw+8
  enc=fU(ft//8,rw);mK=1+enc["pack"]+enc["unpack"]+1
  fz=8*mK+ft
  meta=dict(meta,bytes=mK,encoded_header_packed=ft)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fz=0
 elif container_mode=="no_container":
  signature=0;fz=0
 fN=cT+uncomp_bits
 split={"signature":signature,"metadata":fz,"chunk_headers":
  chunk_headers,"tokens":fN,"end_marker":dA,
  "padding":hj,"end_control":end_control}
 total=sum(split.values());payload=fN+dA;header=total-payload
 fixed=total-fN
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kb),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dS={}
def e6(byte,mode):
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
def dj(data,mode):
 return"".join(e6(byte,mode)for byte in data).encode("ascii")
def ek(mode):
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
def hW(raw,mode):
 dist=[0]*16;ent=0;first= -1;mY=0;dollar=0;quote=0;me=0;u_count=0
 zero=0;one=0;pat=ek(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);me+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    mY+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-me-u_count-zero-one-mY
 return(dollar,quote,me,u_count,zero,one,ent,first,mY,tuple
  (dist),other)
def b2(data,mode,line_size,eol):
 raw=dj(data,mode)
 (dollar,quote,me,u_count,zero,one,ent,first,mY,dist,other)\
  =hW(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,me,u_count,zero,one,ent,first,nB,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,mY,dist,other)
 return body,encoded_chars,stats,lines
def e5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b2(data,alphabet_mode,line_size,eol)
def bN(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ek(mode)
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
 back=bytes(out);again,_c,_s,_l=b2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lG(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=e5(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nd,u_count,zero_count,one_count,
  iY,iB,nB,jI,max_line_len,mean_line_len
  ,lL,nW,qH)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nd,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  lL,"other_body_chars":8*qH,"line_crlfs":8*len(eol)*
  nB,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ
  else 8*len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=bN(gV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"shell",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nd)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",iB),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lL),(
  "hex_digit_distribution",nW),("other_body_chars",qH),(
  "body_chars",kj))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"shell_text":text,"escape_chars":iY,"shell_data":
  payload,"shell_encoded":rn}
fX=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def e1(byte,mode):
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
def da(data,mode):
 return"".join(e1(byte,mode)for byte in data).encode("ascii")
def ee(mode):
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
def hS(raw,mode):
 lv=mode in fX;dist=[0]*(8 if lv else 16);ent=0;first= -1
 dollar=0;quote=0;me=0;u_count=0;x_count=0;i3=0;mY=0
 pat=ee(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);me+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lv:
    i3+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mY+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-me-u_count-x_count-i3-mY
 return(dollar,quote,me,u_count,x_count,i3,ent,first,
  mY,tuple(dist),other)
def bY(data,mode,line_size,eol):
 raw=da(data,mode)
 (dollar,quote,me,u_count,x_count,i3,ent,first,mY,
  dist,other)=hS(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=e1(byte,mode).encode("ascii")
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
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,me,u_count,x_count,i3,ent,first,
  nB,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,mY,dist,other)
 return body,encoded_chars,stats,lines
def e0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bY(data,alphabet_mode,line_size,eol)
def bH(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ee(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in fX:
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
 back=bytes(out);again,_c,_s,_l=bY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lu(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=e0(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nd,u_count,x_count,octal_digit_count,
  iY,iB,nB,jI,max_line_len,mean_line_len
  ,lL,nW,qH)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nd,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lL,"other_body_chars":8*qH,"line_crlfs":8*len(eol)*
  nB,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ
  else 8*len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=bH(gV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"octal",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nd)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iB),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lL),("digit_distribution",nW),("other_body_chars",
  qH),("body_chars",kj))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"octal_text":text,"escape_chars":iY,"octal_data":
  payload,"octal_encoded":rn}
cq=("octalesc",)
def hQ(byte,mode):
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
def eY(data,mode):
 return"".join(hQ(byte,mode)for byte in data).encode("ascii")
def f4(mode):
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
def l6(raw,mode):
 lv=mode in cq;dist=[0]*(8 if lv else 16);ent=0
 first= -1;dollar=0;quote=0;me=0;u_count=0;x_count=0;i3=0;mY=0
 pat=f4(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);me+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lv:
    i3+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mY+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-me-u_count-x_count-i3-mY
 return(dollar,quote,me,u_count,x_count,i3,ent,first,
  mY,tuple(dist),other)
def c7(data,mode,line_size,eol):
 raw=eY(data,mode)
 (dollar,quote,me,u_count,x_count,i3,ent,first,mY,
  dist,other)=l6(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=hQ(byte,mode).encode("ascii")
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
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,me,u_count,x_count,i3,ent,first,
  nB,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,mY,dist,other)
 return body,encoded_chars,stats,lines
def hP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c7(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f4(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cq:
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
 back=bytes(out);again,_c,_s,_l=c7(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pu(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=hP(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nd,u_count,x_count,octal_digit_count,
  iY,iB,nB,jI,max_line_len,mean_line_len
  ,lL,nW,qH)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nd,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lL,"other_body_chars":8*qH,"line_crlfs":8*len(eol)*
  nB,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ
  else 8*len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=cz(gV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"hex",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nd)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iB),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lL),("digit_distribution",nW),("other_body_chars",
  qH),("body_chars",kj))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"hex_text":text,"escape_chars":iY,"hex_data":
  payload,"hex_encoded":rn}
eP=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bl=("octalesc",)
def ea(byte,mode):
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
def cu(data,mode):
 return"".join(ea(byte,mode)for byte in data).encode("ascii")
def cX(mode):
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
def d8(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def fZ(raw,mode):
 ij=mode in eP;lv=mode in bl
 if ij:
  dist=[0]*2
 elif lv:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;me=0;zero_count=0;x_count=0
 i3=0;mY=0;gC=0;pat=cX(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=d8(m,mode);b_count+=token.count(98)
   me+=token.count(92);x_count+=token.count(120)
   if ij:
    gC+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lv:
    i3+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mY+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-me-zero_count-x_count-i3\
  -mY
 return(b_count,one_count,me,zero_count,x_count,i3,ent,
  first,mY,tuple(dist),other,gC)
def bB(data,mode,line_size,eol):
 raw=cu(data,mode)
 (b_count,one_count,me,zero_count,x_count,i3,ent,first,
  mY,dist,other,gC)=fZ(raw,mode)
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
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,me,zero_count,x_count,i3,ent,
  first,nB,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,mY,dist,other,gC)
 return body,encoded_chars,stats,lines
def d9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bB(data,alphabet_mode,line_size,eol)
def bm(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cX(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=d8(m,mode)
   if mode in eP:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bl:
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
def ii(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=d9(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nd,zero_count,x_count,octal_digit_count,
  iY,iB,nB,jI,max_line_len,mean_line_len
  ,lL,nW,qH,binary_digit_count)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nd,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*lL,"other_body_chars":8*qH,
  "line_crlfs":8*len(eol)*nB,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pZ else 8*len(iL),"footer_crlf":0 if
  pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=bm(gV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"binary",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nd),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",iB),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lL),(
  "digit_distribution",nW),("other_body_chars",qH),(
  "body_chars",kj),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"binary_text":text,"escape_chars":iY,"binary_data"
  :payload,"binary_encoded":rn}
dO=("primary","boundary","check","minimal","chrprint")
a7=("primary","boundary","check","minimal","chrprint",
 "dent")
a2=("binesc",);a8=("octalesc",)
def c6(byte,mode):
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
def bV(data,mode):
 return"".join(c6(byte,mode)for byte in data).encode("ascii"
  )
def cw(mode):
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
def c4(m,mode):
 return m.group(1)
def eT(raw,mode):
 gP=mode in a7;ij=mode in a2
 lv=mode in a8
 if gP:
  dist=[0]*10
 elif ij:
  dist=[0]*2
 elif lv:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;me=0;binary_digit_count=0
 x_count=0;i3=0;mY=0;pat=cw(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=c4(m,mode);d_count+=token.count(100)
   me+=token.count(92);x_count+=token.count(120)
   if gP:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ij:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif lv:
    i3+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mY+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-me-binary_digit_count-x_count\
  -i3-mY
 total_digit_count=decimal_digit_count+binary_digit_count+i3+mY
 return(d_count,decimal_digit_count,me,binary_digit_count,x_count,
  i3,ent,first,mY,tuple(dist),other,total_digit_count)
def bn(data,mode,line_size,eol):
 raw=bV(data,mode)
 (d_count,decimal_digit_count,me,binary_digit_count,x_count,
  i3,ent,first,mY,dist,other,total_digit_count)=eT(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=c6(byte,mode).encode("ascii")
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
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,me,binary_digit_count,x_count,
  i3,ent,first,nB,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,mY,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def c5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bn(data,alphabet_mode,line_size,eol)
def be(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cw(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=c4(m,mode)
   if mode in dO:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a2:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a8:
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
def gO(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=c5(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nd,binary_digit_count,x_count,
  octal_digit_count,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,
  total_digit_count)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nd,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lL,"other_body_chars":8*
  qH,"line_crlfs":8*len(eol)*nB,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pZ else 8*len(iL),
  "footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=be(gV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"decimal",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nd),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iB),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lL),("digit_distribution",
  nW),("other_body_chars",qH),("body_chars",kj),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"decimal_text":text,"escape_chars":iY,
  "decimal_data":payload,"decimal_encoded":rn}
dV=("primary","boundary","check","minimal","chrprint")
bb=("primary","boundary","check","minimal","chrprint")
aR=("descesc","dent");a4=("binesc",)
bc=("octalesc",)
def dk(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cG(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dm(byte,mode):
 if mode=="minimal":
  return"\\t"+cG(byte)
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
  return"\\t"+dk(byte)
 return"\\t"+dk(byte)
def b3(data,mode):
 return"".join(dm(byte,mode)for byte in data).encode("ascii"
  )
def cH(mode):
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
def bO(m,mode):
 return m.group(1)
def e8(raw,mode):
 hB=mode in bb
 gP=mode in aR
 ij=mode in a4;lv=mode in bc
 if hB:
  dist=[0]*3
 elif gP:
  dist=[0]*10
 elif ij:
  dist=[0]*2
 elif lv:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;me=0;decimal_digit_count=0
 x_count=0;i3=0;mY=0;pat=cH(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bO(m,mode)
   t_count+=token.count(116);me+=token.count(92);x_count+=token.count(120)
   if hB:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gP:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ij:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lv:
    i3+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mY+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-me-decimal_digit_count\
  -x_count-i3-mY
 total_digit_count=ternary_digit_count+decimal_digit_count+i3+mY
 return(t_count,ternary_digit_count,me,decimal_digit_count,x_count
  ,i3,ent,first,mY,tuple(dist),other,total_digit_count)
def bu(data,mode,line_size,eol):
 raw=b3(data,mode)
 (t_count,ternary_digit_count,me,decimal_digit_count,x_count,
  i3,ent,first,mY,dist,other,total_digit_count)=e8(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dm(byte,mode).encode("ascii")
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
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,me,decimal_digit_count,x_count
  ,i3,ent,first,nB,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,mY,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dl(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bu(data,alphabet_mode,line_size,eol)
def bj(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cH(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bO(m,mode)
   if mode in dV:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a4:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bc:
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
 back=bytes(out);again,_c,_s,_l=bu(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hA(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=dl(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nd,decimal_digit_count,x_count,
  octal_digit_count,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,
  total_digit_count)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nd,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lL,"other_body_chars":8*
  qH,"line_crlfs":8*len(eol)*nB,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pZ else 8*len(iL),
  "footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=bj(gV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"ternary",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nd),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iB),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lL),("digit_distribution",
  nW),("other_body_chars",qH),("body_chars",kj),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"ternary_text":text,"escape_chars":iY,
  "ternary_data":payload,"ternary_encoded":rn}
bU=("primary","boundary","check","minimal","chrprint")
aK=("primary","boundary","check","minimal",
 "chrprint")
aA=("ternesc",);az=("descesc","dent")
aH=("binesc",);aL=("octalesc",)
def bI(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def br(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def au(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bK(byte,mode):
 if mode=="minimal":
  return"\\q"+br(byte)
 if mode=="ternesc":
  return"\\t"+au(byte)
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
  return"\\q"+bI(byte)
 return"\\q"+bI(byte)
def bg(data,mode):
 return"".join(bK(byte,mode)for byte in data).encode(
  "ascii")
def bs(mode):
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
def a6(m,mode):
 return m.group(1)
def cD(raw,mode):
 dI=mode in aK
 hB=mode in aA
 gP=mode in az
 ij=mode in aH
 lv=mode in aL
 if dI:
  dist=[0]*4
 elif hB:
  dist=[0]*3
 elif gP:
  dist=[0]*10
 elif ij:
  dist=[0]*2
 elif lv:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;me=0;ternary_digit_count=0
 x_count=0;i3=0;mY=0;pat=bs(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a6(m,mode)
   q_count+=token.count(113);me+=token.count(92);x_count+=token.count(120)
   if dI:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hB:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gP:
    for c in digits:
     dist[c-48]+=1
   elif ij:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lv:
    i3+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mY+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-me-ternary_digit_count\
  -x_count-i3-mY
 total_digit_count=quaternary_digit_count+ternary_digit_count+i3\
  +mY
 return(q_count,quaternary_digit_count,me,ternary_digit_count,
  x_count,i3,ent,first,mY,tuple(dist),other,
  total_digit_count)
def a1(data,mode,line_size,eol):
 raw=bg(data,mode)
 (q_count,quaternary_digit_count,me,ternary_digit_count,x_count,
  i3,ent,first,mY,dist,other,total_digit_count)=cD(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bK(byte,mode).encode("ascii")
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
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,me,ternary_digit_count,
  x_count,i3,ent,first,nB,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mY,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a1(data,alphabet_mode,line_size,eol)
def aN(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bs(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a6(m,mode)
   if mode in bU:
    value=int(digits,4)
   elif mode in aA:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aH:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aL:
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
 back=bytes(out);again,_c,_s,_l=a1(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dH(seq,line_size=64,alphabet_mode="primary",hk
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=bJ(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nd,ternary_digit_count,x_count,
  octal_digit_count,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,
  total_digit_count)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nd,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lL,
  "other_body_chars":8*qH,"line_crlfs":8*len(eol)*nB,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ else 8*
  len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=aN(gV,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"quaternary",data_mode,n,8*len(iR),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nd),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iB),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lL),("digit_distribution",
  nW),("other_body_chars",qH),("body_chars",kj),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"quaternary_text":text,"escape_chars":iY,
  "quaternary_data":payload,"quaternary_encoded":rn}
dT=("primary","boundary","check","minimal","chrprint")
a9=("primary","boundary","check","minimal","chrprint")
aB=("quatesc",);aQ=("ternesc",)
aP=("descesc","dent");a3=("binesc",)
ba=("octalesc",)
def dd(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cE(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aO(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def df(byte,mode):
 if mode=="minimal":
  return"\\5"+cE(byte)
 if mode=="quatesc":
  return"\\q"+av(byte)
 if mode=="ternesc":
  return"\\t"+aO(byte)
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
  return"\\5"+dd(byte)
 return"\\5"+dd(byte)
def b0(data,mode):
 return"".join(df(byte,mode)for byte in data).encode("ascii"
  )
def cF(mode):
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
def bL(m,mode):
 return m.group(1)
def e2(raw,mode):
 hp=mode in a9
 dI=mode in aB
 hB=mode in aQ
 gP=mode in aP
 ij=mode in a3;lv=mode in ba
 if hp:
  dist=[0]*5
 elif dI:
  dist=[0]*4
 elif hB:
  dist=[0]*3
 elif gP:
  dist=[0]*10
 elif ij:
  dist=[0]*2
 elif lv:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;me=0
 quaternary_digit_count=0;x_count=0;i3=0;mY=0
 pat=cF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bL(m,mode)
   if hp:
    five_count+=token.count(53)
   me+=token.count(92);x_count+=token.count(120)
   if hp:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif dI:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hB:
    for c in digits:
     dist[c-48]+=1
   elif gP:
    for c in digits:
     dist[c-48]+=1
   elif ij:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lv:
    i3+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mY+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-me-quaternary_digit_count\
  -x_count-i3-mY
 total_digit_count=senary_digit_count+quaternary_digit_count+i3+mY
 return(five_count,senary_digit_count,me,quaternary_digit_count,
  x_count,i3,ent,first,mY,tuple(dist),other,
  total_digit_count)
def bt(data,mode,line_size,eol):
 raw=b0(data,mode)
 (five_count,senary_digit_count,me,quaternary_digit_count,x_count,
  i3,ent,first,mY,dist,other,total_digit_count)=e2(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=df(byte,mode).encode("ascii")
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
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,me,quaternary_digit_count,
  x_count,i3,ent,first,nB,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mY,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def de(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bt(data,alphabet_mode,line_size,eol)
def bh(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cF(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bL(m,mode)
   if mode in dT:
    value=int(digits,5)
   elif mode in aB:
    value=int(digits,4)
   elif mode in aQ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a3:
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
 back=bytes(out);again,_c,_s,_l=bt(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ho(seq,line_size=64,alphabet_mode="primary",hk=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=de(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nd,quaternary_digit_count,x_count,
  octal_digit_count,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,
  total_digit_count)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nd,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lL,
  "other_body_chars":8*qH,"line_crlfs":8*len(eol)*nB,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ else 8*
  len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=bh(gV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"quinary",data_mode,n,8*len(iR),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nd),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iB),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lL),("digit_distribution",nW),("other_body_chars",
  qH),("body_chars",kj),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"quinary_text":text,"escape_chars":iY,
  "quinary_data":payload,"quinary_encoded":rn}
bT=("primary","boundary","check","minimal","chrprint")
aI=("primary","boundary","check","minimal",
 "chrprint")
ac=("pentaesc",)
ad=("tetraesc",);am=("triesc",)
ak=("duoesc",);aq=("unesc",)
aF=("nonesc",);ap=("octesc",)
al=("septesc",);aG=("senesc",)
ax=("quinesc",);af=("quatesc",)
ay=("ternesc",);aw=("descesc","dent")
aE=("binesc",);aJ=("octalesc",)
def bE(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def bo(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def ab(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def aj(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def ao(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aC(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def an(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aD(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def ar(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def at(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bG(byte,mode):
 if mode=="minimal":
  return"\\h"+bo(byte)
 if mode=="pentaesc":
  return"\\p"+aa(byte)
 if mode=="tetraesc":
  return"\\q"+ab(byte)
 if mode=="triesc":
  return"\\t"+aj(byte)
 if mode=="duoesc":
  return"\\d"+ag(byte)
 if mode=="unesc":
  return"\\u"+ao(byte)
 if mode=="nonesc":
  return"\\9"+aC(byte)
 if mode=="octesc":
  return"\\8"+an(byte)
 if mode=="septesc":
  return"\\7"+ai(byte)
 if mode=="senesc":
  return"\\6"+aD(byte)
 if mode=="quinesc":
  return"\\5"+ar(byte)
 if mode=="quatesc":
  return"\\q"+ae(byte)
 if mode=="ternesc":
  return"\\t"+at(byte)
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
  return"\\h"+bE(byte)
 return"\\h"+bE(byte)
def bf(data,mode):
 return"".join(bG(byte,mode)for byte in data).encode(
  "ascii")
def bp(mode):
 if mode=="minimal":
  return re.compile(rb"\\h(0|[1-9ABCDEF][0-9ABCDEF]{0,1})")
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
 return re.compile(rb"\\h([0-9ABCDEF]{2})")
def a5(m,mode):
 return m.group(1)
def cA(raw,mode):
 dD=mode in aI
 cP=mode in ac
 cS=mode in ad
 eJ=mode in am
 ev=mode in ak
 fQ=mode in aq
 i2=mode in aF
 fB=mode in ap
 eG=mode in al
 jf=mode in aG
 hp=mode in ax
 dI=mode in af
 hB=mode in ay
 gP=mode in aw
 ij=mode in aE
 lv=mode in aJ
 if dD:
  dist=[0]*16
 elif cP:
  dist=[0]*15
 elif cS:
  dist=[0]*14
 elif eJ:
  dist=[0]*13
 elif ev:
  dist=[0]*12
 elif fQ:
  dist=[0]*11
 elif i2:
  dist=[0]*9
 elif fB:
  dist=[0]*8
 elif eG:
  dist=[0]*7
 elif jf:
  dist=[0]*6
 elif hp:
  dist=[0]*5
 elif dI:
  dist=[0]*4
 elif hB:
  dist=[0]*3
 elif gP:
  dist=[0]*10
 elif ij:
  dist=[0]*2
 elif lv:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;h_count=0;hexadecary_digit_count=0;me=0
 pentadecary_digit_count=0;x_count=0;i3=0;mY=0
 pat=bp(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a5(m,mode)
   if dD:
    h_count+=token.count(104)
   me+=token.count(92);x_count+=token.count(120)
   if dD:
    hexadecary_digit_count+=len(digits)
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cP:
    pentadecary_digit_count+=len(digits)
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif cS:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif eJ:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif ev:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif fQ:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif i2:
    for c in digits:
     dist[c-48]+=1
   elif fB:
    for c in digits:
     dist[c-48]+=1
   elif eG:
    for c in digits:
     dist[c-48]+=1
   elif jf:
    for c in digits:
     dist[c-48]+=1
   elif hp:
    for c in digits:
     dist[c-48]+=1
   elif dI:
    for c in digits:
     dist[c-48]+=1
   elif hB:
    for c in digits:
     dist[c-48]+=1
   elif gP:
    for c in digits:
     dist[c-48]+=1
   elif ij:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lv:
    i3+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mY+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-h_count-hexadecary_digit_count-me-pentadecary_digit_count\
  -x_count-i3-mY
 total_digit_count=hexadecary_digit_count+pentadecary_digit_count+i3\
  +mY
 return(h_count,hexadecary_digit_count,me,pentadecary_digit_count,
  x_count,i3,ent,first,mY,tuple(dist),other,
  total_digit_count)
def a0(data,mode,line_size,eol):
 raw=bf(data,mode)
 (h_count,hexadecary_digit_count,me,pentadecary_digit_count,
  x_count,i3,ent,first,mY,dist,other,total_digit_count)=cA(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bG(byte,mode).encode("ascii")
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
 nB=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(h_count,hexadecary_digit_count,me,pentadecary_digit_count,
  x_count,i3,ent,first,nB,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mY,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a0(data,alphabet_mode,line_size,eol)
def aM(body,mode,line_size,eol,na):
 if not body:
  return b""if not na else None
 o1=[];pos=0
 for idx,ln in enumerate(na):
  q9=body[pos:pos+ln]
  if len(q9)!=ln:
   return None
  pos+=ln;o1.append(q9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o1:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o1)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bp(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a5(m,mode)
   if mode in bT:
    value=int(digits,16)
   elif mode in ac:
    value=int(digits,15)
   elif mode in ad:
    value=int(digits,14)
   elif mode in am:
    value=int(digits,13)
   elif mode in ak:
    value=int(digits,12)
   elif mode in aq:
    value=int(digits,11)
   elif mode in aF:
    value=int(digits,9)
   elif mode in ap:
    value=int(digits,8)
   elif mode in al:
    value=int(digits,7)
   elif mode in aG:
    value=int(digits,6)
   elif mode in ax:
    value=int(digits,5)
   elif mode in af:
    value=int(digits,4)
   elif mode in ay:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aE:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aJ:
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
 back=bytes(out);again,_c,_s,_l=a0(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dC(seq,line_size=64,alphabet_mode="primary",hk
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ge(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mm(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nZ=(data_bits+7)//8;data_bytes=dict_bytes+nZ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nZ*8-data_bits)).to_bytes(nZ,"big")if nZ else b""
  else:
   sym=bytes(nZ)
  payload=dictionary+sym;byte_pad=nZ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iS=(f"-----begin {member_name}-----")
  iL=(f"-----end {member_name}-----")
 else:
  iS=(f"-----BEGIN {member_name}-----")
  iL=(f"-----END {member_name}-----")
 iR=iS.encode()+eol;iK=iL.encode()+eol
 rn,kj,stats,lines=bF(payload,alphabet_mode,
  line_size,eol)
 (h_count,hexadecary_digit_count,nd,pentadecary_digit_count,
  x_count,octal_digit_count,iY,iB,nB,jI,
  max_line_len,mean_line_len,lL,nW,qH,
  total_digit_count)=stats
 nz=len(lines)
 pZ=container_mode in("no_header_footer","header_footer_excluded")
 kI=b""if pZ else iR
 kJ=b""if pZ else iK;body=rn+(eol if lines else b"")
 text=kI+body+kJ
 split={"header":0 if pZ else 8*len(iS),"header_crlf":0 if
  pZ else 8*len(eol),"h_chars":8*h_count,"hexadecary_digit_chars":8
  *hexadecary_digit_count,"backslash_chars":8*nd,
  "pentadecary_digit_chars":8*pentadecary_digit_count,"x_chars":8*x_count
  ,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lL
  ,"other_body_chars":8*qH,"line_crlfs":8*len(eol)*nB,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pZ else 8*
  len(iL),"footer_crlf":0 if pZ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hm=data_bits;iQ=total-hm;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pZ:
   if not raw.startswith(iR):
    ok=False
   raw=raw[len(iR):]
   if not raw.endswith(iK):
    ok=False
   raw=raw[:len(raw)-len(iK)]if iK else raw
  gV=raw
  if gV!=body:
   ok=False
  hl=aM(gV,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hl is None:
   ok=False;hl=b""
  ku=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hl)!=ku:
   ok=False
  if alphabet_mode=="check":
   if len(hl)<4:
    ok=False;hl=b""
   else:
    body,chk=(hl[:-4],hl[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hl=body
  if hl!=payload:
   ok=False
  if len(hl)!=data_bytes:
   ok=False
  fork=hl
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eI=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eI-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ki=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ki+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ki))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iQ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iQ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nE=((0,n,"hexadecary",data_mode,n,8*len(iR),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(iS,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nz,len(iR),kj,nB,byte_pad,len
  (text),kj,nz,iY,len(iK),len(
  iK),len(text),line_size,data_mode,len(iR),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iS.encode()),tuple(iL.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iR)),("data_bytes",data_bytes),("lines",
  nz),("encoded_chars",kj),("line_breaks",nB),(
  "escape_count",iY),("text_bytes",len(text)),("h_count",h_count
  ),("hexadecary_digit_count",hexadecary_digit_count),("backslash_count",
  nd),("pentadecary_digit_count",pentadecary_digit_count),(
  "x_count",x_count),("octal_digit_count",octal_digit_count),(
  "first_escape_pos",iB),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lL),(
  "digit_distribution",nW),("other_body_chars",qH),(
  "body_chars",kj),("total_digit_count",total_digit_count))
 return{"total":total,"header":iQ,"preamble":iQ,
  "payload":hm,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nE,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nB,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iQ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nB,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nB,"archive_pad_bytes":nB,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,kj,nB,kj),
  "trailer_hex":(tuple(iK),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iR),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iR),"main_block":len
  (iR),"file_block":len(iR),"archive_block_bytes":len(
  iR)+len(iK),"dir_offset":len(iR),
  "dir_length":nz,"offsets":(len(iR),),"header_bytes":
  iR,"hexadecary_text":text,"escape_chars":iY,
  "hexadecary_data":payload,"hexadecary_encoded":rn}
def bS(ids):
 key=tuple(ids)
 if key in dS:
  return dS[key]
 result=ah(list(ids));dS[key]=result
 return result
def ah(ids):
 freq=iM(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=cQ(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=dC(ids)
 cl=float(dC(ids,alphabet_mode="pentaesc")[
  "total"])
 cn=float(dC(ids,alphabet_mode="tetraesc")[
  "total"])
 dK=float(dC(ids,alphabet_mode="triesc")[
  "total"])
 dw=float(dC(ids,alphabet_mode="duoesc")[
  "total"])
 eN=float(dC(ids,alphabet_mode="unesc")["total"]
  )
 hf=float(dC(ids,alphabet_mode="nonesc")["total"])
 eA=float(dC(ids,alphabet_mode="octesc")["total"
  ])
 dJ=float(dC(ids,alphabet_mode="septesc")[
  "total"])
 hs=float(dC(ids,alphabet_mode="senesc")["total"])
 fE=float(ho(ids)["total"])
 cR=float(dH(ids)["total"])
 fM=float(hA(ids)["total"])
 fd=float(gO(ids)["total"])
 gD=float(ii(ids)["total"])
 mZ=float(pu(ids)["total"]);i4=float(lu(ids)["total"])
 jk=float(lG(ids)["total"])
 i8=float(lB(ids)["total"]);pz=float(rC(ids)["total"])
 mz=float(o5(ids)["total"]);kR=float(mX(ids)["total"])
 lO=float(n6(ids)["total"]);lS=float(n8(ids)["total"])
 lz=float(nH(ids)["total"]);nD=float(qc(ids)["total"])
 qg=float(r6(ids)["total"]);gA=float(ie(ids)["total"])
 oe=float(qR(ids)["total"])
 gv=float(h8(ids)["total"])
 gx=float(ia(ids)["total"])
 gw=float(h9(ids)["total"])
 gz=float(ic(ids)["total"])
 gs=float(h6(ids)["total"])
 gu=float(h7(ids)["total"])
 gy=float(ib(ids)["total"])
 lW=float(od(ids)["total"]);oc=float(qP(ids)["total"])
 n9=float(qM(ids)["total"]);m3=float(pw(ids)["total"])
 m0=float(pv(ids)["total"]);mV=float(pr(ids)["total"])
 oa=float(qN(ids)["total"]);nC=float(qb(ids)["total"])
 ol=float(qT(ids)["total"]);mc=float(oQ(ids)["total"])
 m9=float(pF(ids)["total"]);md=float(oR(ids)["total"])
 mk=float(oX(ids)["total"]);nL=float(qh(ids)["total"])
 oP=float(q1(ids)["total"]);kh=float(mw(ids)["total"])
 n2=float(qG(ids)["total"])
 ht=float(ji(ids)["total"])
 oi=float(qS(ids)["total"]);lX=float(oj(ids)["total"])
 kL=float(mW(ids)["total"]);qQ=float(sF(ids)["total"])
 ip=float(j4(ids)["total"]);np=float(pS(ids)["total"])
 en=float(e9(ids,0.5)[0])if n else 0.0
 i0=float(k6(ids)["total"])
 k7=float(nn(ids)["total"]);k4=float(nk(ids)["total"])
 nj=float(pO(ids)["total"]);k5=float(nl(ids)["total"])
 nm=float(pQ(ids)["total"])
 hw=float(jn(ids)["total"])
 ni=float(pL(ids)["total"]);lY=float(om(ids)["total"])
 gF=float(io(ids)["total"])
 fe=float(gQ(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rl=kn(ids)
 pm_c=r0(ids);gol=iO(ids);rans_c=nK(ids);tans_c=n1(ids)
 m8,_,_=g1(freq)
 kS=float(sum(f*m8[x]for x,f in freq.items()))
 fJ=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 rD=n*h_bits;_,pN=rH(ids);bwt=oW(ids);ppm=qe(ids)
 ctw=o6(ids);rep=eE(ids);dmc=pd(ids)
 k8=float(no(ids)["total"])
 hh=[("hexadecary",b_lz),("pentadecary",cl),(
  "tetradecary",cn),("tridecary",dK),(
  "duodecary",dw),("undecary",eN),("nonary",
  hf),("octonary",eA),("septenary",dJ)
  ,("senary",hs),("quinary",fE),("quaternary",
  cR),("ternary",fM),("decimal",fd),(
  "binary",gD),("hex",mZ),("octal",i4),("shell"
  ,jk),("regex",i8),("js",pz),("css",mz),(
  "hent",kR),("uesc",lO),("utf7",lS),("puny",
  lz),("pct",nD),("qp",qg),("base91",gA),(
  "z85",oe),("base45",gv),("base62",gx),(
  "base58",gw),("base85",gz),("base16",gs),
  ("base32",gu),("base64",gy),("yenc",lW),(
  "xxe",oc),("uue",n9),("hqx",m3),("hog",m0),
  ("grp",mV),("wad",oa),("pak",nC),("zoo",ol)
  ,("arc",mc),("lha",m9),("arj",md),("cab",mk
  ),("rar",nL),("ar",oP),("cpio",kh),("tar",
  n2),("7z",ht),("zip",oi),("zlib",lX),(
  "gzip",kL),("xz",qQ),("bzip2",ip),("lzx",
  np),("lznt1",i0),("lzrw",k7),("lzjb",k4
  ),("lzf",nj),("lzma",k5),("lzo",nm),("snappy",
  hw),("lz4",ni),("zstd",lY),("brotli",
  gF),("deflate",fe),("lzss",k8),("lzw",
  float(pR(ids)["total"])),("lz77",k8),("adaptive_huffman",
  float(fa(ids))),("elias_delta",float(rl["totals"][
  "delta"])),("elias_gamma",float(rl["totals"]["gamma"])),(
  "elias_omega",float(rl["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",kS),
  ("shannon_length",fJ),("fixed_length",float(n*mm(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",rD),(
  "arithmetic_terminated",rD+2 if n else 0.0),("adaptive_arithmetic"
  ,en),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",pN)]
 it=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hh)
 elems=core["elements"];counts=core["counts"];nf=counts.get("literal",0)
 rep_n=0;kx=0;sq=nf;g8=core["archive_blocks"]
 eL=core["extra_n"];q6=core["chunks"]
 def nY(vals):
  return(r12(rP(vals)),r12(nu(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(r1(vals)))
 def mD(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kc(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];pH=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 rF=sorted(pH,key=lambda r:(-r[1],repr(r[0])))[:10]
 k0=sorted(pH,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mm(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 lI=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "h_chars",split["h_chars"]),("hexadecary_digit_chars",split[
  "hexadecary_digit_chars"]),("backslash_chars",split["backslash_chars"])
  ,("pentadecary_digit_chars",split["pentadecary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 sj=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];iq=[e[6]for e in elems]
 fD=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-rD),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),sq,nf,rep_n,kx,q6,
  g8,eL,n,r12(ratio(sq,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kx,sq)),nY(ml_vals),nY(of_vals)
  ,nY(iq),mD(ml_vals),mD(of_vals),mD
  (core["rep_slots"]),mD([e[2]for e in elems]),lI,(core[
  "wlit"],core["chunk_size"],core["window"]),(q6,g8,
  eL),(sq,q6,n),tuple(rF),tuple(k0),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sj,kc((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kc((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",q6,q6),("header_block",g8,q6),(
  "extra_block",eL,q6),("token",sq,sq),(
  "literal",nf,sq),("rep_match",rep_n,sq),(
  "explicit_match",kx,sq),("match",rep_n+kx,sq)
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
 jq=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 i6,prev=[],None
 for k in ks:
  pc=dC(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rh=(0.0,)*6
  else:
   rh=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  i6.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rh);prev=vals
 cM=(fD,it,jq,tuple(
  i6))
 primary=per_token
 def jr(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=dC(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def j5(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 hC=[jr("line_76",line_size=76),jr("line_72",
  line_size=72),jr("no_wrapping",line_size=0),jr(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jr
  ("minimal_hexadecary",alphabet_mode="minimal"),jr(
  "pentadecary_escape",alphabet_mode="pentaesc"),jr(
  "tetradecary_escape",alphabet_mode="tetraesc"),jr(
  "tridecary_escape",alphabet_mode="triesc"),jr(
  "duodecary_escape",alphabet_mode="duoesc"),jr(
  "undecary_escape",alphabet_mode="unesc"),jr("nonary_escape",
  alphabet_mode="nonesc"),jr("octonary_escape",alphabet_mode=
  "octesc"),jr("septenary_escape",alphabet_mode="septesc"),
  jr("senary_escape",alphabet_mode="senesc"),jr(
  "quinary_escape",alphabet_mode="quinesc"),jr(
  "quaternary_escape",alphabet_mode="quatesc"),jr(
  "ternary_escape",alphabet_mode="ternesc"),jr("decimal_escape",
  alphabet_mode="descesc"),jr("decimal_entity",alphabet_mode=
  "dent"),jr("binary_escape",alphabet_mode="binesc"),jr
  ("hex_escape",alphabet_mode="hexesc"),jr("octal_escape",
  alphabet_mode="octalesc"),jr("shell_escape",alphabet_mode=
  "shellesc"),jr("regex_escape",alphabet_mode="regexesc"),
  jr("js_escape",alphabet_mode="jsesc"),jr("css_escape"
  ,alphabet_mode="cssesc"),jr("html_entity",alphabet_mode="hent"
  ),jr("chr_printable",alphabet_mode="chrprint"),jr(
  "checksum_double_sha256",alphabet_mode="check"),jr("lf",
  line_mode="lf"),jr("longer_label",label_mode="longer"),
  jr("no_header_footer",container_mode="no_header_footer"),
  jr("header_footer_excluded",container_mode=
  "header_footer_excluded"),jr("crlfs_excluded",container_mode=
  "crlfs_excluded"),jr("container_excluded",container_mode=
  "data_only"),jr("data_8bit",data_mode="byte8"),jr(
  "data_utf8_newline",data_mode="utf8"),jr("data_dictionary",
  data_mode="dictionary"),jr("reversed",list(reversed(ids))),
  jr("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jr("hapax_removed",[x for x in ids if x not in hapax]),
  jr("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  hC.append(jr(f"cap_{cap_k}_overflow",j5(
   cap_k)))
 half=n//2
 rW=[jr("first_half",ids[:half]),jr("second_half",
  ids[half:]),jr("even_positions",ids[1::2]),jr(
  "odd_positions",ids[0::2])]
 if hapax:
  mG=ge(hapax)[0];pe=[x for x in ids if x!=mG]
 else:
  pe=list(ids)
 rj=[]
 for x in ids:
  rj.append(x)
  if x in hapax:
   rj.append(x)
 jg=[jr("drop_one_hapax_type",pe),jr(
  "duplicate_hapax",rj)]
 variants=(tuple(hC),tuple(rW),tuple(jg))
 sgt=sl(freq)if n else{"h":0.0,"p0":0.0}
 qz=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=lD(freq)[0];katz_h=g2(freq)[0];jm_h=kq(jm_qs(freqs))
 kn_h,mkn_h,_=kX(freq);wb_h,ob,_=lU(freq)
 rp,qp,sd_b=dq(ids);huff_l=ratio(kS,n)
 nT=ratio(fJ,n);rt=float(mm(v))if v>1 else 0.0
 hZ=(e9(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(pN,n)
 lz_c=len(k3(ids)["phrases"]);rJ=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 r3=ratio(sum(ppm["escape_counts"].values()),n)
 rp=[("hexadecary",ratio(b_lz,n)*ln2),("pentadecary",ratio(
  cl,n)*ln2),("tetradecary",ratio(cn,n)*ln2
  ),("tridecary",ratio(dK,n)*ln2),("duodecary",ratio(
  dw,n)*ln2),("undecary",ratio(eN,n)*ln2),(
  "nonary",ratio(hf,n)*ln2),("octonary",ratio(eA,n)
  *ln2),("septenary",ratio(dJ,n)*ln2),("senary",ratio(
  hs,n)*ln2),("quinary",ratio(fE,n)*ln2),(
  "quaternary",ratio(cR,n)*ln2),("ternary",ratio(
  fM,n)*ln2),("decimal",ratio(fd,n)*ln2),("binary",
  ratio(gD,n)*ln2),("hex",ratio(mZ,n)*ln2),("octal",
  ratio(i4,n)*ln2),("shell",ratio(jk,n)*ln2),("regex",
  ratio(i8,n)*ln2),("js",ratio(pz,n)*ln2),("css",ratio(
  mz,n)*ln2),("hent",ratio(kR,n)*ln2),("uesc",ratio(
  lO,n)*ln2),("utf7",ratio(lS,n)*ln2),("puny",ratio(
  lz,n)*ln2),("pct",ratio(nD,n)*ln2),("qp",ratio(qg,
  n)*ln2),("base91",ratio(gA,n)*ln2),("z85",ratio(oe,n)*
  ln2),("base45",ratio(gv,n)*ln2),("base62",ratio(gx,
  n)*ln2),("base58",ratio(gw,n)*ln2),("base85",ratio(
  gz,n)*ln2),("base16",ratio(gs,n)*ln2),("base32",
  ratio(gu,n)*ln2),("base64",ratio(gy,n)*ln2),("yenc"
  ,ratio(lW,n)*ln2),("xxe",ratio(oc,n)*ln2),("uue",ratio(
  n9,n)*ln2),("hqx",ratio(m3,n)*ln2),("hog",ratio(m0
  ,n)*ln2),("grp",ratio(mV,n)*ln2),("wad",ratio(oa,n)*ln2),
  ("pak",ratio(nC,n)*ln2),("zoo",ratio(ol,n)*ln2),("arc",
  ratio(mc,n)*ln2),("lha",ratio(m9,n)*ln2),("arj",ratio(
  md,n)*ln2),("cab",ratio(mk,n)*ln2),("rar",ratio(nL
  ,n)*ln2),("ar",ratio(oP,n)*ln2),("cpio",ratio(kh,n)*ln2),
  ("tar",ratio(n2,n)*ln2),("7z",ratio(ht,n)*ln2),("zip",
  ratio(oi,n)*ln2),("zlib",ratio(lX,n)*ln2),("gzip",ratio(
  kL,n)*ln2),("xz",ratio(qQ,n)*ln2),("bzip2",ratio(
  ip,n)*ln2),("lzx",ratio(np,n)*ln2),("lznt1",ratio(
  i0,n)*ln2),("lzrw",ratio(k7,n)*ln2),("lzjb",ratio(
  k4,n)*ln2),("lzf",ratio(nj,n)*ln2),("lzma",ratio(
  k5,n)*ln2),("lzo",ratio(nm,n)*ln2),("snappy",ratio(
  hw,n)*ln2),("lz4",ratio(ni,n)*ln2),("zstd",ratio(
  lY,n)*ln2),("brotli",ratio(gF,n)*ln2),("deflate",
  ratio(fe,n)*ln2),("lzss",ratio(k8,n)*ln2),("lzw",
  ratio(pR(ids)["total"],n)*ln2),("lz77",ratio(k8,n)*ln2),(
  "adaptive_huffman",ratio(fa(ids),n)*ln2),("elias_delta",
  ratio(rl["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rl[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rl["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",r3),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",rJ),(
  "huffman",huff_l*ln2),("shannon_length",nT*ln2),("fixed_length",
  rt*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(rD+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  hZ*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qz),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  ob),("perks",gR(freqs,ratio(1,v))[0]),("laplace",
  gR(freqs,1.0)[0]),("jeffreys",gR(freqs,0.5)[0]),(
  "wolpert_wolf",gR(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",rU(freqs)["primary"])]+rp
 lA={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sk=sd_b/ln2;entropy_comp=[]
 for label,val in rp:
  val_b=val if label in lA else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sk)),r12(ratio(val_b-per_token,sk))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qp]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];o7=mA=rc=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);o7+=ratio(count,v)
  mA+=ratio(k*count,n)
  mT=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rc+=mT
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  pM=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=pM
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   o7),r12(mA),r12(mT),r12(rc),r12(pM),r12
   (cum_lz),r12(rP([occ_lengths[i]for i in idx])),r12(rP([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rc+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(rP([occ_lengths[i
  ]for i in gt_idx])),r12(rP([first_pos[x]for x in gt]))))
 mv=(h_bits,per_token)
 gS=ge(x for x,f in freq.items()if f>=3);per_id=[]
 r8,r7={},{}
 for ident in gS:
  f=freq[ident];p=ratio(f,n);nR= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;rX=list(ids);rX.remove(ident)
  qK=[x for x in ids if x!=ident]
  def leave(seq):
   qx=iM(seq)
   hb=(cQ(qx)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(dC(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mv):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,p5=leave(rX);typ,qJ=leave(qK)
  r8[ident]=qJ[1]-mv[1];r7[ident]=p5[1]-mv[1]
  jZ=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(nR),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(jZ),r12(ratio(jZ,b_lz)))+occ+typ)
 if gS:
  mf=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  q2=[ge(x for x in gS if test(r8[x]))for
   test in mf]
  mJ=sorted(gS,key=lambda x:(-freq[x],repr(x)))
  pf=sorted(gS,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(r8[x]),r12(r7[x])
    )
  eligible=(len(gS),stats4([r8[x]for x in gS]),
   stats4([r7[x]for x in gS]),[(len(bd),bd)for bd in
   q2],[entry(x)for x in mJ[:10]],[entry(x)for x in pf[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nu(vals)),r12(r1(vals))]
  bands={"above_mean":ge(x for x,f in freq.items()if f*v>n),
   "at_mean":ge(x for x,f in freq.items()if f*v==n),
   "below_mean":ge(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"hexadecary":cM,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def lN(ids):
 freq=iM(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def mE():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def ix():
 out=[]
 for text in mE():
  out+=re.findall(r"analyze_results identifier-hexadecary-escape",text,
   flags=re.IGNORECASE)
 return out
def dv():
 return sum(len(re.findall(r"identifier-hexadecary-escape",t,flags=re.
  IGNORECASE))for t in mE())
def test_analyze_results_identifier_hexadecary_escape_total():
 ids=ck();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_hexadecary_escape_maximum():
 ids=ck()
 assert max(iM(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gr(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_hexadecary_escape_minimum():
 ids=ck()
 assert min(iM(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gr(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_hexadecary_escape_plugin():
 r5=bS(ck())
 assert r5["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_hexadecary_escape_primary():
 r5=bS(ck())
 assert r5["hexadecary"]==EXPECTED_HEXADECARY
 assert r5["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HEXADECARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","h_chars",
  "hexadecary_digit_chars","backslash_chars","pentadecary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==16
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HEXADECARY[1])==95
 assert EXPECTED_HEXADECARY[1][0][0]=="hexadecary"
 assert EXPECTED_HEXADECARY[1][1][0]=="pentadecary"
 assert EXPECTED_HEXADECARY[1][2][0]=="tetradecary"
 assert EXPECTED_HEXADECARY[1][3][0]=="tridecary"
 assert EXPECTED_HEXADECARY[1][4][0]=="duodecary"
 assert EXPECTED_HEXADECARY[1][5][0]=="undecary"
 assert EXPECTED_HEXADECARY[1][6][0]=="nonary"
 assert EXPECTED_HEXADECARY[1][7][0]=="octonary"
 assert EXPECTED_HEXADECARY[1][8][0]=="septenary"
 assert EXPECTED_HEXADECARY[1][9][0]=="senary"
 assert EXPECTED_HEXADECARY[1][10][0]=="quinary"
 assert EXPECTED_HEXADECARY[1][11][0]=="quaternary"
 assert EXPECTED_HEXADECARY[1][12][0]=="ternary"
 assert EXPECTED_HEXADECARY[1][13][0]=="decimal"
 assert EXPECTED_HEXADECARY[1][14][0]=="binary"
 assert EXPECTED_HEXADECARY[1][15][0]=="hex"
 assert EXPECTED_HEXADECARY[1][16][0]=="octal"
 assert EXPECTED_HEXADECARY[1][17][0]=="shell"
 assert EXPECTED_HEXADECARY[1][18][0]=="regex"
 assert EXPECTED_HEXADECARY[1][19][0]=="js"
 assert EXPECTED_HEXADECARY[1][20][0]=="css"
 assert EXPECTED_HEXADECARY[1][21][0]=="hent"
 assert EXPECTED_HEXADECARY[1][22][0]=="uesc"
 assert EXPECTED_HEXADECARY[1][23][0]=="utf7"
 assert EXPECTED_HEXADECARY[1][24][0]=="puny"
 assert EXPECTED_HEXADECARY[1][25][0]=="pct"
 assert EXPECTED_HEXADECARY[1][26][0]=="qp"
 assert EXPECTED_HEXADECARY[1][27][0]=="base91"
 assert EXPECTED_HEXADECARY[1][28][0]=="z85"
 assert EXPECTED_HEXADECARY[1][29][0]=="base45"
 assert EXPECTED_HEXADECARY[1][30][0]=="base62"
 assert EXPECTED_HEXADECARY[1][31][0]=="base58"
 assert EXPECTED_HEXADECARY[1][32][0]=="base85"
 assert EXPECTED_HEXADECARY[1][33][0]=="base16"
 assert EXPECTED_HEXADECARY[1][34][0]=="base32"
 assert EXPECTED_HEXADECARY[1][35][0]=="base64"
 assert EXPECTED_HEXADECARY[1][36][0]=="yenc"
 assert EXPECTED_HEXADECARY[1][37][0]=="xxe"
 assert EXPECTED_HEXADECARY[1][38][0]=="uue"
 assert EXPECTED_HEXADECARY[1][39][0]=="hqx"
 assert EXPECTED_HEXADECARY[1][40][0]=="hog"
 assert EXPECTED_HEXADECARY[1][41][0]=="grp"
 assert EXPECTED_HEXADECARY[1][42][0]=="wad"
 assert EXPECTED_HEXADECARY[1][43][0]=="pak"
 assert EXPECTED_HEXADECARY[1][44][0]=="zoo"
 assert EXPECTED_HEXADECARY[1][45][0]=="arc"
 assert EXPECTED_HEXADECARY[1][46][0]=="lha"
 assert EXPECTED_HEXADECARY[1][47][0]=="arj"
 assert EXPECTED_HEXADECARY[1][48][0]=="cab"
 assert EXPECTED_HEXADECARY[1][49][0]=="rar"
 assert EXPECTED_HEXADECARY[1][50][0]=="ar"
 assert EXPECTED_HEXADECARY[1][51][0]=="cpio"
 assert EXPECTED_HEXADECARY[1][52][0]=="tar"
 assert EXPECTED_HEXADECARY[1][53][0]=="7z"
 assert EXPECTED_HEXADECARY[1][54][0]=="zip"
 assert EXPECTED_HEXADECARY[1][55][0]=="zlib"
 assert EXPECTED_HEXADECARY[1][56][0]=="gzip";assert prim[42][22][7][0]=="h_count"
 assert prim[42][22][8][0]=="hexadecary_digit_count"
 assert prim[42][22][9][0]=="backslash_count"
 assert prim[42][22][10][0]=="pentadecary_digit_count"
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
 assert EXPECTED_HEXADECARY[1][57][0]=="xz"
 for row in EXPECTED_HEXADECARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HEXADECARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_hexadecary_escape_prefix():
 rows=EXPECTED_HEXADECARY[3];prim=EXPECTED_HEXADECARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_hexadecary_escape_variants():
 r5=bS(ck())
 assert r5["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==45
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_hexadecary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hexadecary_escape_comp():
 r5=bS(ck())
 assert r5["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==128
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["hexadecary",
  "pentadecary","tetradecary","tridecary","duodecary","undecary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert r5["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert r5["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_hexadecary_escape_spectrum():
 r5=bS(ck())
 assert r5["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_hexadecary_escape_eligible():
 r5=bS(ck())
 assert r5["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_hexadecary_escape_elig_ids():
 oT=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);oT+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(oT)==EXPECTED_ELIGIBLE[0]
 assert len(set(oT))==len(oT);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(oT);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hexadecary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 oV=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert oV==sorted(oV)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_hexadecary_escape_summary():
 r5=bS(ck())
 assert r5["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_hexadecary_escape_bands():
 r5=bS(ck())
 assert r5["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_hexadecary_escape_top_shares():
 ids=ck();assert lN(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_hexadecary_escape_top10():
 freq=iM(ck())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_hexadecary_escape_bottom10():
 freq=iM(ck())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_hexadecary_escape_dist():
 freq=iM(ck())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_hexadecary_escape_probes():
 gamma=0.5772156649015328606;assert abs(ri(1)+gamma)<1e-9
 assert abs(qI(1)-math.pi**2/6)<1e-9;assert ex(5)=="00101"
 assert et(5)=="01101";assert eB(4)=="101000"
 assert bD(1)==[0];assert bD(2)==[1]
 assert bD(3)==[0,0];assert bD(4)==[1,0]
 assert dn(0)==8
 assert bF(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,0
  ,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bF(b"\x00","primary",64,b"\r\n")[0]==b"\\h00"
 assert bF(b"Hello","primary",64,b"\r\n")[0]==b"\\h48\\h65\\h6C"b"\\h6C\\h6F"
 assert bF(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bF(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]==b"\\h0\\h1\\hA\\hFF"
 assert bF(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert aM(b"\\p000\\p120\r\n","pentaesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aM(b"\\p121\r\n","pentaesc",64,b"\r\n",[5])is None
 assert bF(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert aM(b"\\q000\\q143\r\n","tetraesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aM(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert bF(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aM(b"\\t000\\t168\r\n","triesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aM(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bF(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bF(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bF(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bF(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bF(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bF(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bF(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\h5C\\h00"
 assert aM(b"\\h00\r\n","primary",64,b"\r\n",[4])==b"\x00"
 assert aM(b"\\h48\\h65\r\n","primary",64,b"\r\n",[8
  ])==b"He"
 assert aM(b"\\hFF\r\n","primary",64,b"\r\n",[4])==b"\xff"
 assert aM(b"\\h0a\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\h0b\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\h0c\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\h0d\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\h0e\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\h0f\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\h0G\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"h00\r\n","primary",64,b"\r\n",[3])is None
 assert aM(b"\\h0\r\n","primary",64,b"\r\n",[3])is None
 assert aM(b"\\h0\\h1\\hA\\hFF\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert aM(b"\\h00\r\n","minimal",64,b"\r\n",[4])is None
 assert aM(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aM(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert aM(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aM(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aM(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aM(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aM(b"\\8000\\8377\r\n","octesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aM(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aM(b"\\7000\\7513\r\n","septesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aM(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aM(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aM(b"\\t100111\r\n","ternesc",64,b"\r\n",[8]
  )is None
 assert bF(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aM(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bF(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aM(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aM(b"Hi&<>$'\\h5C\\h00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert aM(b"\\h00 \r\n","primary",64,b"\r\n",[5])is None
 assert aM(b"\\h00\t\r\n","primary",64,b"\r\n",[5])is None
 assert aM(b"\xff\\h00\r\n","primary",64,b"\r\n",[5]
  )is None
 mn=bF(b"foob","check",64,b"\r\n")
 qi=aM(mn[0]+b"\r\n","check",64,b"\r\n"
  ,[len(r)for r in mn[3]])
 assert qi[:4]==b"foob";assert len(qi)==8
 single=dC(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hexadecary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hexadecary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("h_count",single["data_bytes"])
 assert single["fields"][8]==("hexadecary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslash_count",single["data_bytes"])
 assert single["fields"][10]==("pentadecary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=dC(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"];core=dC(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 pJ=dC([f"x{i}"for i in range(70)]);assert pJ["chunks"]==1
 assert pJ["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"pentaesc"},{"alphabet_mode":"tetraesc"},{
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
  assert dC(seq,**kw)["decode_ok"]is True,kw
 assert ho(seq)["decode_ok"]is True
 assert dH(seq)["decode_ok"]is True
 assert hA(seq)["decode_ok"]is True
 assert lG(seq)["decode_ok"]is True
 assert lB(seq)["decode_ok"]is True;assert rC(seq)["decode_ok"]is True
 assert o5(seq)["decode_ok"]is True;assert mX(seq)["decode_ok"]is True
 assert nH(seq)["decode_ok"]is True;assert qc(seq)["decode_ok"]is True
 assert ie(seq)["decode_ok"]is True;assert qR(seq)["decode_ok"]is True
 assert h8(seq)["decode_ok"]is True
 assert h8(seq)["decode_ok"]is True
 assert ia(seq)["decode_ok"]is True;assert qN(seq)["decode_ok"]is True
 assert qb(seq)["decode_ok"]is True;assert oQ(seq)["decode_ok"]is True
 assert oR(seq)["decode_ok"]is True;assert oX(seq)["decode_ok"]is True
 assert qh(seq)["decode_ok"]is True;assert q1(seq)["decode_ok"]is True
 assert mw(seq)["decode_ok"]is True
 assert ji(seq)["decode_ok"]is True;assert qS(seq)["decode_ok"]is True
 assert oj(seq)["decode_ok"]is True;assert mW(seq)["decode_ok"]is True
 assert sF(seq)["decode_ok"]is True;assert j4(seq)["decode_ok"]is True
 assert pS(seq)["decode_ok"]is True;assert k6(seq)["decode_ok"]is True
 assert nk(seq)["decode_ok"]is True;assert pO(seq)["decode_ok"]is True
 assert nl(seq)["decode_ok"]is True;assert pQ(seq)["decode_ok"]is True
 assert jn(seq)["decode_ok"]is True;assert pL(seq)["decode_ok"]is True
 assert om(seq)["decode_ok"]is True
 assert io(seq)["decode_ok"]is True
 assert gQ(seq)["decode_ok"]is True
 assert no(seq)["decode_ok"]is True;assert q0(seq)["decode_ok"]is True
 assert fa(seq)==q0(seq)["total"];empty=bS([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["hexadecary"][3]==()
 ql=bS(["a"]*20);assert ql["eligible"][0]==1
 assert ql["plugin"][0]==0.0;assert ql["primary"]>0.0
 nw=["a","b","a","c","a","b"];mixed=bS(nw)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert r0(seq)["decode_ok"]is True
 assert iO(seq)["decode_ok"]is True
 assert n1(seq)["decode_ok"]is True;assert nK(seq)["decode_ok"]is True
 assert kn(seq)["decode_ok"]is True;assert pR(seq)["decode_ok"]is True
def test_analyze_results_identifier_hexadecary_escape_first_last():
 ids=ck();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert ix()==EXPECTED_DOC_ANCHORS
 assert dv()==EXPECTED_DOC_OCCURRENCES
