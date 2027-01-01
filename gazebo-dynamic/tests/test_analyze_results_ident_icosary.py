"""Static parity contract (#9134): scripts/analyze_results.py identifier-icosary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_icosary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_icosary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_ICOSARY,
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
def cn():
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
def i2(ids):
 return Counter(ids)
def gG(ids,target):
 return sorted(x for x,f in i2(ids).items()if f==target)
def nL(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def r6(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sj(vals):
 if not vals:
  return 0.0
 mu=r6(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(r6(vals)),r12(nL(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def cX(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rz(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def qY(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sc(freqs,n=None,v=None,js=None,nx=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nx is None:
  nx=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nx):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rz(big_a+1)-sum(((f+a)/big_a)*rz(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);r1=rows[0]if rows else None
 for r in rows:
  if r1 is None or r["w"]>r1["w"]:
   r1=r
 return{"rows":rows,"primary":primary,"map":r1,"n":n,"v":v}
hU=0.5772156649015328606
def cQ(k):
 pJ=sum(1/j for j in range(1,k));psi_k= -hU+pJ
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 pO=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*pO
def cT(freq):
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
def dB(ids):
 freq=i2(ids);n,v=len(ids),len(freq)
 kI=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jr=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kI],[(label,0.0)for label in
   jr],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=cX(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sg=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+cQ(f))for f in freq.
  values())
 pm=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pm*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  p1=0.0
  for ident,f in freq.items():
   sr=dict(freq);sr[ident]-=1;p1+=(f/n)*cX(sr)
  nn=n*h-(n-1)*p1
 else:
  nn=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 rH=[("miller_madow",h+corr),("panzeri_treves",sg),(
  "grassberger",grassberger),("hausser_strimmer",cT(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nn)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sA=sum(1 for f in freq.values()if f>10)
 rw=sum(1 for f in freq.values()if 2<=f<=10)
 kn=(sA+rw/theta if theta>0 else float(v))
 if pm>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pm*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pm+v1/pm*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 i5=(v/pm if pm>0 else float(v))
 qI=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",kn),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  i5),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return rH,qI,sd_b
def g5(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rz(big_a+1)-sum(((f+beta)/big_a)*rz(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def f6(freqs,ss):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or ss>=1:
  return 0.0
 return-sum((1-ss)*(f/n)*math.log((1-ss)*(f/n))for f in freqs)
def sT(freqs,ss,split):
 base=f6(freqs,ss)
 if ss>0 and split>0:
  return base+ss*math.log(split/ss)
 return base
def mc(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);ss=v1/(n+v1)if n+v1>0 else 0.0
 return(f6(freqs,ss),sT(freqs,ss,v1),ss)
def kJ(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def iM(ps,qs):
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
def kn_qs(freqs,pu=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pu*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pu,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fO(freq):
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
 _,_,_,_,c1,c2,c3=fO(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def le(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kJ(qs),kJ(qms),lam
def hl(freq):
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
def ld(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kJ(jm_qs(freqs)),hl(freq))
def pQ(freq,ol=5,pu=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>ol for f in freqs];rx=n if n_q is None else n_q
 qs=[(f-pu)/rx if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);ss=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sF=sum(u for u,s in zip(lower,seen)if not s)
  alpha=ss/sF if sF else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kJ(qs),"alpha":alpha,"r":ss,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hk(freq):
 raw=pQ(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,ol=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>ol for f in freqs];rx=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rx if s and rx else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kJ(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def lT(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def eT(freq,kmax=10,q4=False,use_z=True,jD=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qk=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qk):
  q=qk[idx-1]if idx else 0;t=(qk[idx+1]if idx+1<len(qk)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qk if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jD is not None:
  b=jD;a=r6([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if q4 else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=r6(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def n8(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sD(freq,kmax=10,q4=False,use_z=True,jD=None,
 ss=None,pu="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=eT(freq,kmax=kmax,q4=
  q4,use_z=use_z,jD=jD)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if ss is None else ss
 def pG(k):
  if pu=="none":
   return float(k)
  if pu=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return n8(k,b)
 fstars=[pG(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kJ(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jA(freq):
 raw=sD(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def cU(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hg(sU):
 items=sorted(sU.items())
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
def bB(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hK(freq):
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
def dN(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hg(freq);h_bits=cX(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fn(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mF(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lq(seq):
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
def rX(seq,mb=None):
 parse=lq(seq);v=(len(set(seq))if mb is None else mb)
 literal=mF(max(v,1))
 bits=sum(mF(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mF(max(parse["dict_size"],1))
 return parse,float(bits)
def rY(seq):
 n=len(seq);freq=i2(seq)
 h_bits=(cX(freq)/math.log(2)if n else 0.0);parse,bits=rX(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def lZ(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jy(seq):
 sent="__sentinel__";sl=set(seq)
 while sent in sl:
  sent+="_"
 return sent
def hP(ranks):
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
def bR(ranks):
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
def lH(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sz(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bC(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pd(seq,fW="first",qe=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=lZ)
 if fW=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=bR([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jy(seq);ext=seq+[sent]
  if fW=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hP([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sz(last)
 if qe is not None:
  hw=list(qe)
 elif sent is not None:
  hw=[sent]+alphabet
 else:
  hw=alphabet
 mtf=lH(last,hw)
 h_mtf_bits=bC(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bC(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 mL=[];idx=primary_index
 for _ in range(m):
  mL.append(last[idx]);idx=lf[idx]
 sq=mL[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sq==ext,}
def qw(seq,nK=2,method="C",l8=True,qc=None):
 seq=list(seq);n=len(seq);sP=len(set(seq))
 sQ=(sP if qc is None else qc)
 contexts={o:{}for o in range(nK+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jl=None
  for order in range(nK,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rt=contexts[order].get(ctx)
   if not rt:
    escape_counts[order]+=1
    continue
   total=sum(rt.values());distinct=len(rt);c=rt.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jl=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jl is None:
   jl= -1;prob*=(1/sQ if sQ>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jl)
  if l8 or jl<0:
   top=nK
  else:
   top=jl
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rt=contexts[order].setdefault(ctx,Counter());rt[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def ny(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pp(seq,nJ=2,alpha=0.5,prior=0.5,kg=None):
 seq=list(seq);n=len(seq);sP=len(set(seq))
 sO=(sP if kg is None else kg);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sb(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nJ,t)+1)]
  for ctx in path:
   sb(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*sO)if sO>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jt=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if sO>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*sO))
  mI=None;mH=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nJ:
    new_pw=node["log_pe"]
   else:
    if mI is not None:
     node["sum_child"]+=(mH-mI)
    new_pw=ny(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mI,mH=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jt;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qh(node,depth,nJ=2,prior=0.5):
 if depth==nJ:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jp(seq,tie="min_repr",kA="overlap",ol=2,cap=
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
  if kA=="nonoverlap":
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
  if best<ol:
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
def fw(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fw(a,rules)+fw(b,rules)
def eQ(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jp(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mF(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pw(seq,alpha0=0.5,ol=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def nO(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[nO(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  bS=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=ol and(not guard or bS>st["tc"][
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
def nY(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gs(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def oO(freq,m,alloc="primary"):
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
def n0(seq,m=None,alloc="primary",eA="asc",rL=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=i2(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if eA=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gs(freq)
 q=oO(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nQ=(list(range(n))if rL else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nQ:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rB=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rB+math.log2(x_final)
 else:
  total_bits=float(8*(rB+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qR=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qR[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qR[slot]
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
 pC=list(reversed(seq))if rL else list(seq)
 decode_ok=bool(ok and decoded==pC)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rB,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rB-len
  (stack),"decoded":decoded}
def gu(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def oi(seq,table_l=None,alloc="primary",eA="asc",
 rL=False,end_state=None,hN=None,spread=2654435761):
 seq=list(seq);freq=i2(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if eA=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gs(freq)
 q=oO(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gu(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nQ=(list(range(n))if rL else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nQ:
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
 initial=cur;rB=sum(nb_by_pos)
 if hN is None:
  hN=r_bits
 total_bits=float(hN+rB)if n else 0.0;stack=list(emitted)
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
 pC=list(reversed(seq))if rL else list(seq)
 decode_ok=bool(ok and decoded==pC and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rB,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rB if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fF(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fE(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fF(m)
 return q+1+(b-1 if rem<cutoff else b)
def dL(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fF(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def fT(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gs(freq)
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
def i4(ids,nZ="freq_desc",rK=None,unary="zeros_one"):
 ids=list(ids);freq=i2(ids);order=fT(ids,freq,nZ)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rK is not None:
  m_star=rK
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fE(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fE(r,m_star)for r in occ_ranks]
 codewords={x:dL(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fF(m_star);ok=True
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
def dI(v):
 return 2*(v.bit_length()-1)+1
def dH(v):
 fl=v.bit_length()-1
 return dI(fl+1)+fl
def dJ(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fA(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def eJ(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def eF(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return eJ(fl+1)+suffix
def eN(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def bT(v):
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
def eW(v):
 return"0"*(v-1)+"1"
hT=(("delta",eF,dH),("gamma",
 eJ,dI),("omega",eN,dJ)
 ,("fibonacci",bT,fA),("unary",eW,
 lambda v:v))
def e7(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def e6(bits,pos):
 head,pos=e7(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def e8(bits,pos):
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
dW={"delta":e6,"gamma":e7,"omega":
 e8}
def kG(ids,nZ="freq_desc",offset=0):
 ids=list(ids);freq=i2(ids);order=fT(ids,freq,nZ)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in hT:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=dW[label](bits,pos)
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
def lO(freq,limit=10,no=False,qU=False,
 eK=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mF(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gs(freq);rank={x:i for i,x in enumerate(asc)}
 def sG(x):
  return-rank[x]if qU else rank[x]
 sH=[(freq[x],0,sG(x),x)for x in asc]
 sH.sort(key=lambda t:(t[0],t[1],t[2]))
 if eK:
  queue=sorted(sH,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sH)
 for _level in range(used,1,-1):
  qp=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qp.append((a[0]+b[0],1,len(qp),(a,b)))
  merged=sH+qp
  merged.sort(key=lambda t:(t[0],-t[1]if no else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def si(ids,limit=10,**kw):
 ids=list(ids);freq=i2(ids)
 lengths,feasible,used=lO(freq,limit,**kw);codewords={}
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
oE="\uffffNYT"
def oN(counts,distinct,lJ,i9,fJ):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fJ is not None:
   weight=counts.get(x,0)+(fJ or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if i9:
  heap.append((lJ,0,oE,len(distinct),("leaf",oE)))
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
def jU(seq,bitstring,distinct,width,la,lJ,
 lS,fJ):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rQ=(lS or fJ is not None or len(counts)<v)
  root,_paths,rg=oN(counts,distinct,lJ,rQ,
   fJ)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==oE:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(la):
    return False,pos,len(bitstring)-pos
   symbol=la[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def ri(seq,lJ=1.0,lS=False,ja="id_asc",
 jJ=False,f5=False,fJ=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jJ:
  width=mF(v+1)
 else:
  width=mF(v)
 if ja=="first":
  la=[]
  for x in seq:
   if x not in la:
    la.append(x)
 else:
  la=list(distinct)
 pN={x:i for i,x in enumerate(la)};counts={};rows=[];mB=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  ju=x in counts;g0=counts.get(x,0)
  if f5:
   counts[x]=g0+1
  rQ=(lS or fJ is not None or len(counts)<v)
  _root,paths,rg=oN(counts,distinct,lJ,rQ,
   fJ)
  if ju:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fJ is not None or ju or f5:
   code=paths[x]
   if ju:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qj=paths[oE];fixed=format(pN[x],"b").zfill(width)if width else""
   code=qj+fixed;split[0]+=len(qj);split[1]+=width
  if not ju:
   first_bits[x]=len(code)
  cum+=len(code);mB.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,ju,g0,code,len(code),cum))
  if not f5:
   counts[x]=g0+1
 bitstring="".join(mB)
 fI=(lS or fJ is not None or len(counts)<v)
 _root,final_paths,final_depths=oN(counts,distinct,lJ,
  fI,fJ)
 if f5:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=jU(seq,bitstring,distinct,width,
   la,lJ,lS,fJ)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fo(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mF(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;rO=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,oE,v,nyt))
  rO(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pj=c1 or c2
   if pj:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pj))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def j6(seq,i,window,max_len,overlap,jG):
 n=len(seq);pa,best_d=0,0;r4=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=r4 if overlap else min(r4,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pa or(jG and ell==pa and ell>0):
   pa,best_d=ell,d
   if pa==r4 and not jG:
    break
 return pa,best_d
def nF(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jG=False,hm=True,lE=True,fM=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mF(v)if v>1 else 0;lk=(1 if hm else 0)+width
 mR=mF(window)if window>1 else 0
 pS=mF(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,rf=j6(seq,i+1,window,max_len,overlap,jG
    )
   if pz>=ell+1:
    g7=True
  if g7:
   charge=lk;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lE else 0)+mR+pS);cum+=charge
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
def gm(seq,order):
 freq=i2(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gs(freq)
def lx(codes,initial,offset=0,cap=None,pf=None,lF=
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
  out.extend(cur);skip=(lF is not None and len(prev)>=lF)
  if not skip:
   if cap is not None and pf=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pf=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def p8(seq,order="sorted",offset=0,cap=None,pf=None,
 lF=None,md="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gm(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lF is not None and len(w)>=lF:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pf=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pf=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rh,r9 in raw:
  if md=="fixed_final":
   width=mF(max(2,final_size))
  elif md=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mF(vv))
  elif md=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mF(r9+1))
  else:
   width=max(1,mF(r9))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,r9),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,r9))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lx([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pf=pf,lF=lF)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bu(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);l9=limit if feasible else mF(m)
 order={x:i for i,x in enumerate(alphabet)}
 sH=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sH)
 for _level in range(l9,1,-1):
  qp=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qp.append((a[0]+b[0],1,len(qp),(a,b)))
  queue=sorted(sH+qp,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def jX(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def g4(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jG=False,header_mode="primary",iP=4,qa=15,
 pF=False,kX=False,pg=False,ho=False,
 ck=None):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ho:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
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
 if pg:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bu(freq,alphabet,qa)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=jX(lengths,alphabet)
  pY={x:codes[x]for x in ll_alphabet if x in codes}
  kF={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pF:
   w_ll=mF(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bu(ll_freq,ll_alphabet,qa)
  if kX:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bu(dist_freq,dist_alphabet,qa)
  pY=jX(ll_lengths,ll_alphabet)
  kF=jX(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pg:
  header=3+iP*len(alphabet)
 else:
  lm=(len(ll_alphabet)if ck is None else
   ck)
  header=(3+iP*lm+iP*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kh=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kh.append(pY[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kh.append(pY[("len",ell)])
   kh.append(kF[arg])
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
 kh.append(pY[("eob",)]);bits="".join(kh)
 rev_ll={c:x for x,c in pY.items()}
 qG={c:x for x,c in kF.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qG),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qG:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qG[hit_d]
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
def c9(seq,pos,fB,mode):
 if mode=="single":
  return 0
 if fB:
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
  if fB:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bG(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def iF(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jG=False,gZ="primary",n4=4,iP=4
 ,header_mode="primary",qa=15,ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ho:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 gY=[];sh=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sh.append((start,arg))
  else:
   ob=sh[0][0]if sh else start
   gY.append((ob,list(sh),ell,arg));sh=[]
 if sh:
  gY.append((sh[0][0],list(sh),0,0))
 n_ctx=bG(gZ);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fB=True
 for _start,lits,_ell,_d in gY:
  for pos1,sym in lits:
   ctx=c9(seq,pos1-1,fB,gZ);fB=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bu(lit_freq[c],distinct,64 if qa is
  None else qa)for c in range(n_ctx)]
 ns=[jX(lit_lengths[c],distinct)for c in range(n_ctx)]
 mK=sorted({(len(lits),ell)for _s,lits,ell,_d in gY})
 cmd_alphabet=mK+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in gY:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bu(cmd_freq,cmd_alphabet,64 if qa is
  None else qa)
 mJ=jX(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(n4)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*n4;explicit=0;gW=[]
 for _s,_lits,ell,d in gY:
  if not ell:
   gW.append(None)
   continue
  if n4 and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;gW.append(sym)
  if n4:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:n4]
 dist_lengths=bu(dist_freq,dist_alphabet,64 if qa
  is None else qa)
 kF=jX(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+iP*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kh=[]
 for idx,(start,lits,ell,d)in enumerate(gY,1):
  pair=(len(lits),ell);rq=cmd_lengths[pair];kh.append(mJ[pair])
  pW=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   pW.append(ln);kh.append(ns[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pv=0
  if ell:
   sym_d=gW[idx-1];pv=dist_lengths[sym_d]
   kh.append(kF[sym_d]);kz=start+len(lits)
   for j in range(ell):
    allocated[kz-1+j]+=(rq+pv)/ell
    covered_counts[seq[kz-1+j]]+=1
  charge=rq+sum(pW)+pv;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rq,
   pv,tuple(pW),sum(pW),charge,payload))
  g1=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);g1+=seq[cs-1:cs-1+ell]
  for x in set(g1):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kh.append(mJ[("eob",)]);bits="".join(kh)
 su={c:x for x,c in mJ.items()}
 sv=[{c:x for x,c in codes.items()}for codes in ns]
 qG={c:x for x,c in kF.items()}
 r3=max((len(c)for c in su),default=0)
 r5=[max((len(c)for c in rev),default=0)for rev in sv]
 qb=max((len(c)for c in qG),default=0)
 def qB(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pt=[];cb=True
 while True:
  sym,pos2=qB(su,pos,r3)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if gZ=="single":
    ctx=0
   elif cb:
    base=0;ctx=(2*base+(len(decoded)%2)if gZ=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if gZ=="primary":
     ctx=base
    elif gZ=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cb=False;lit,pos2=qB(sv[ctx],pos,r5[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qB(qG,pos,qb)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pt):
     ok=False
     break
    d=pt[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if n4:
    pt=[d]+[x for x in pt if x!=d];pt=pt[:n4]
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
def jZ(sU,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 sK=sum(sU.get(x,0)for x in alphabet)
 if rest<=0 or sK<=0:
  return q
 raw={x:rest*sU.get(x,0)/sK for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-sU.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oD(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jG=False,n4=3,fse_l=4096,hn="fse",
 iP=4,header_mode="primary",qa=15,ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ho:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qO=[];sh=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sh.append((start,arg))
  else:
   od=sh[0][0]if sh else start
   qO.append((od,list(sh),ell,arg));sh=[]
 if sh:
  qO.append((sh[0][0],list(sh),0,0))
 fK=[];jd=[]
 for _s,lits,_ell,_d in qO:
  for pos1,sym in lits:
   fK.append(pos1);jd.append(sym)
 lit_n=len(jd);lit_freq=Counter(jd);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=jZ(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,64 if qa is
   None else qa)
  for pos1,sym in zip(fK,jd):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  i3=list(jd);fse_ok=True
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
   x=jd[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fK[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;i3=[]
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
   i3.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and i3==jd and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qO})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qO);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qO if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qO if ell);ring=[]
 ring_hits=[0]*n4;explicit=0;repeat_n=0;lV=[]
 for _s,_lits,ell,d in qO:
  if not ell:
   lV.append(None)
   continue
  if n4 and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  lV.append(sym)
  if n4:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:n4]
 lM={s for s in lV if s}
 of_alphabet=([("R",k+1)for k in range(n4)if("R",k+1)in lM
  ]+sorted((s for s in lM if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in lV if s)
 limit=64 if qa is None else qa
 ll_lengths=bu(ll_freq,ll_alphabet,limit)
 ml_lengths=bu(ml_freq,ml_alphabet,limit)
 of_lengths=bu(of_freq,of_alphabet,limit)
 pY=jX(ll_lengths,ll_alphabet)
 qd=jX(ml_lengths,ml_alphabet)
 qm=jX(of_lengths,of_alphabet)
 cf=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+iP*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cf)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qM=0;kC=0;kh=[];iV=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qO,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=lV[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+iV
  if ell:
   kz=start+ll
   for j in range(ell):
    allocated[kz-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kz-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;kC+=charge
  qM+=ll_len+ml_len+of_len;kh.append(pY[ll])
  if ell:
   kh.append(qd[ell]);kh.append(qm[of_sym])
  kx=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kx,lit_nb,ll_len,ml_len,
   of_len,charge,kC))
  g1=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;g1+=seq[cs-1:cs-1+ell]
  for x in set(g1):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qM+=eob_len;kh.append(pY[("eob",)])
 bits="".join(kh);payload=lit_bits+qM
 rev_ll={c:x for x,c in pY.items()};rev_ml={c:x for x,c in qd.items()}
 rev_of={c:x for x,c in qm.items()}
 def qB(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nu=list(i3);pos=0;ok=fse_ok;pt=[]
 while ok:
  sym,pos2=qB(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nu):
   ok=False
   break
  decoded.extend(nu[:ll]);nu=nu[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qB(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qB(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pt):
    ok=False
    break
   d=pt[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if n4:
   pt=[d]+[x for x in pt if x!=d];pt=pt[:n4]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nu and pos==qM==len(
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
def p2(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jG=False,hy=16,hn="fixed",l4=
 8,header_mode="primary",ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 width_v=max(1,mF(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ho:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qO=[];sh=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sh.append((start,arg))
  else:
   od=sh[0][0]if sh else start
   qO.append((od,list(sh),ell,arg));sh=[]
 if sh:
  qO.append((sh[0][0],list(sh),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qO for _p,sym in lits)
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def m7(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kC=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qO,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*m7(ll);ml_ext=8*m7(ell-4)if ell else 0
  qn=hy if ell else 0
  charge=(l4+ll_ext+ml_ext+qn+lit_bits);kC+=charge
  split["token"]+=l4;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qn;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kz=start+ll;per=(l4+ll_ext+ml_ext+qn)/ell
   for j in range(ell):
    allocated[kz-1+j]+=per;covered_counts[seq[kz-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,l4,lit_bits,ll_ext,ml_ext,
   qn,charge,kC))
  g1=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;g1+=seq[cs-1:cs-1+ell]
  for x in set(g1):
   covering_counts[x]+=1
 payload=kC;decoded=[]
 nu=[sym for _s,lits,_e,_d in qO for _p,sym in lits];ok=True
 for _start,lits,ell,d in qO:
  ll=len(lits)
  if ll>len(nu):
   ok=False
   break
  decoded.extend(nu[:ll]);nu=nu[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nu)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jE(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jG=False,mM="cheapest",hn="fixed",
 fQ="primary",qV="primary",ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 width_v=max(1,mF(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ho:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mY=[];sh=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sh.append((start,arg))
  else:
   if sh:
    mY.append((sh[0][0],list(sh),0,0));sh=[]
   mY.append((start,[],ell,arg))
 if sh:
  mY.append((sh[0][0],list(sh),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mY for _p,sym in lits)
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oh(ll):
  if qV=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def iK(ell,d):
  if mM=="copy2":
   return 24,"copy_2"
  if mM=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fQ!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kC=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(mY,1):
  if lits:
   ll=len(lits);tag=8*oh(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kC+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kC))
   g1=[sym for _p,sym in lits]
  else:
   charge,label=iK(ell,d);kC+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kC))
   g1=seq[start-1:start-1+ell]
  for x in set(g1):
   covering_counts[x]+=1
 payload=kC;decoded=[]
 nu=[sym for _s,lits,_e,_d in mY for _p,sym in lits];ok=True
 for _start,lits,ell,d in mY:
  ll=len(lits)
  if ll>len(nu):
   ok=False
   break
  decoded.extend(nu[:ll]);nu=nu[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nu)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def p7(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jG=False,mM="cheapest",hn="fixed",
 header_mode="primary",qV="primary",ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 width_v=max(1,mF(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ho:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mY=[];sh=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sh.append((start,arg))
  else:
   if sh:
    mY.append((sh[0][0],list(sh),0,0));sh=[]
   mY.append((start,[],ell,arg))
 if sh:
  mY.append((sh[0][0],list(sh),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mY for _p,sym in lits)
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oh(ll):
  if qV=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def iK(ell,d):
  if mM=="medium":
   return 24,"medium_copy"
  if mM=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 k4=0
 if header_mode!="excluded":
  k4=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kC=0
 split={"header":k4//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":k4//2}
 for idx,(start,lits,ell,d)in enumerate(mY,1):
  if lits:
   ll=len(lits);tag=8*oh(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kC+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kC))
   g1=[sym for _p,sym in lits]
  else:
   charge,label=iK(ell,d);kC+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kC))
   g1=seq[start-1:start-1+ell]
  for x in set(g1):
   covering_counts[x]+=1
 payload=kC;decoded=[]
 nu=[sym for _s,lits,_e,_d in mY for _p,sym in lits];ok=True
 for _start,lits,ell,d in mY:
  ll=len(lits)
  if ll>len(nu):
   ok=False
   break
  decoded.extend(nu[:ll]);nu=nu[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=k4+payload;ok=bool(ok and decoded==seq and not nu)
 return{"total":total,"header":k4,"preamble":k4,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nC(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jG=False,qC=4,hn="fixed",header_mode=
 "primary",ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 width_v=max(1,mF(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ho:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;k3=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kC=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];n3= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;g1=[arg]
  else:
   d=arg;pT=mF(ell)
   if qC>0 and d in ring:
    n3=ring.index(d);charge=4+pT;split["rep_match"]+=charge
   else:
    n3= -1;charge=20+pT;split["explicit_match"]+=charge
   if qC>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qC:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   g1=seq[start-1:start-1+ell]
  kC+=charge
  elements.append((idx,kind,start,ell,d,n3,charge,kC))
  for x in set(g1):
   covering_counts[x]+=1
 payload=kC;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=k3+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":k3,"preamble":k3,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def p5(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jG=False,sx=32,hn="fixed",header_mode=
 "primary",ol=8,ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 width_v=max(1,mF(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ho:
   raw.append(("literal",i));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sx):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kC=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hD=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hD;split["control"]+=8;split["literal_payload"]+=hD
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   g1=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,kC+charge))
  else:
   _k,start,d,ell=item
   if ell<=ol:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g1=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,kC+charge))
  kC+=charge
  for x in set(g1):
   covering_counts[x]+=1
 payload=kC;decoded=[];ok=True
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
def nB(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jG=False,block=8,hn="fixed",header_mode=
 "primary",match_charge=16,ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 width_v=max(1,mF(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ho:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rR=len(raw)
 blocks=(rR+block-1)//block if rR else 0;full_blocks=rR//block
 partial_items=rR%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kC=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iD=block if idx<=full_blocks*block else partial_items
  lD=8.0/iD if iD else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lD
   allocated[start]+=charge;g1=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lD;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g1=seq[start:start+ell]
  kC+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kC if kC!=int(kC)else int(
   kC)))
  for x in set(g1):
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
def nE(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jG=False,block=8,hn="fixed",header_mode=
 "primary",match_charge=16,ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 width_v=max(1,mF(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ho:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=j6(seq,i,window,max_len,overlap,jG)
  g7=ell<min_match
  if lazy and not g7 and i+1<n:
   pz,_dn=j6(seq,i+1,window,max_len,overlap,jG)
   if pz>=ell+1:
    g7=True
  if g7:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rR=len(raw)
 blocks=(rR+block-1)//block if rR else 0;full_blocks=rR//block
 partial_items=rR%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kC=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iD=block if idx<=full_blocks*block else partial_items
  lD=8.0/iD if iD else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lD
   allocated[start]+=charge;g1=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lD;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g1=seq[start:start+ell]
  kC+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kC if kC!=int(kC)else int(
   kC)))
  for x in set(g1):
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
def gl(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def lu(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jG=False,block=8,hn="fixed",header_mode=
 "primary",match_charge=16,ho=False,cg=None):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 width_v=max(1,mF(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if ho:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cg if cg else gl(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=j6(chunk,i,eff_w,cap,overlap,jG);g7=ell<min_match
   if lazy and not g7 and i+1<len(chunk):
    lb2=cg if cg else gl(i+1)
    pz,_dn=j6(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jG)
    if pz>=ell+1:
     g7=True
   if g7:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hn=="huffman":
  lit_lengths=bu(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 dR=[0]*len(chunks)
 for item in raw:
  dR[item[0]]+=1
 blocks=sum((c+block-1)//block for c in dR)
 full_blocks=sum(c//block for c in dR)
 partial_blocks=sum(1 for c in dR if c%block)
 partial_items=dR[-1]%block if dR else 0;pl=Counter()
 iE=[];lc=[]
 for item in raw:
  ci=item[0];hE=pl[ci];pl[ci]+=1;bi=hE//block
  lc.append((ci,bi))
 iC=Counter(lc);block_starts=[];jv=set()
 for item,key in zip(raw,lc):
  if key not in jv:
   jv.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kC=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 eP=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lD=8.0/iC[lc[idx-1]]
  hf=(16.0/dR[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lD+hf;allocated[start]+=charge
   g1=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lD+hf
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g1=seq[start:start+ell]
  eP[ci]+=base;kC+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),kC if kC!=int(kC)else
   int(kC)))
  for x in set(g1):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rl=(dR[ci]+block-1)//block
  eP[ci]+=8*rl+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),dR[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),eP[ci])for ci in range(len(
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
def mp(of,ring,jq):
 if jq and of in ring:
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
 if jq:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def p9(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jG=False,jq=True,hn=
 "huffman",header_mode="primary",kP=0,ho=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 pN={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mF(v))if v>1 else 1
 kj=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kj):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if ho:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pN[block[i]],None
     ))
    i+=1
    continue
   ell,d=j6(block,i,window,max_len,overlap,jG)
   g7=ell<min_match
   if lazy and not g7 and i+1<len(block):
    pz,_dn=j6(block,i+1,window,max_len,overlap,jG)
    if pz>=ell+1:
     g7=True
   if g7:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pN[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mp(d,ring,jq);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 dQ=[0]*len(kj)
 for item in raw:
  dQ[item[0]]+=1
 ht=[];eL=[];block_headers=[]
 for bi in range(len(kj)):
  items=[r for r in raw if r[0]==bi];nI=Counter(r[9]for r in items)
  pU=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hg(nI);ll,_,_=hg(pU)
  ht.append(ml);eL.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nI)+4*len(pU))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kC=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 eO=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hn=="fixed":
   nH=width_v
  else:
   nH=ht[bi][sym]
  jb=eL[bi][ls]if ls is not None else 0
  kO=extra+(kP if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nH;split["length_tree"]+=jb
  split["extra_offset"]+=kO;iy=nH+jb+kO
  element_bases.append(iy)
  hf=(block_headers[bi]/dQ[bi]if dQ[
   bi]else 0.0)
  charge=iy+hf
  if kind=="literal":
   allocated[start]+=charge;g1=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g1=seq[start:start+ell]
  eO[bi]+=iy;kC+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),kC if kC!=int(
   kC)else int(kC)))
  for x in set(g1):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kj):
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
     if jq:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jq:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),dQ[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),eO[bi])for bi in range(len(
  kj)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kj),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in ht),"length_distinct":sum(
  len(x)for x in eL),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bH(sy):
 bits=bin(sy+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kl(seq,block_size=4096,sL=True,sM=True,sN=True
 ,eR=False,group_size=50,header_mode="primary",iY=
 False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq))
 kj=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];r7=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];he=0;kC=0.0;decoded=[];ok=True
 for bi,block in enumerate(kj):
  base=bi*block_size;eC=gs(set(block));sent=jy(block)
  if eR:
   alphabet=[sent]+eC
  else:
   alphabet=eC+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sL:
   ext=block+[sent];order=bR([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   iL=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   iL=[base+j for j in range(len(block))]
  if sM:
   mtf=lH(last,alphabet)
  else:
   mtf=[]
  r7.extend(mtf)
  dA=([ln for val,ln in sz(mtf)if val==0]if sM
   else[])
  zero_runs.extend(dA);coded=[]
  if sM:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sN:
     sy=1
     while j+sy<len(mtf)and mtf[j+sy]==0:
      sy+=1
     cover=tuple(range(j,j+sy))
     for sym in bH(sy):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sy
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;iI=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;iI=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if iY:
   width=max(1,mF(iI))if iI>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    iI)}
   l0=0
  else:
   lengths=bu(freq,list(range(iI)),20);l0=5
   qx=lengths[0]
   for sym in range(iI):
    l0+=1+2*abs(lengths[sym]-qx);qx=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(iI))
  groups= -(-len(coded)//group_size);he+=groups;fV=3+15+groups
  i6=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  ky=sum(lengths[sym]for sym,_k,_c in coded)
  qo=(i6+fV+l0);block_headers.append(i6)
  block_overheads.append(qo);split["block_header"]+=i6
  split["selector"]+=fV;split["table_header"]+=l0
  split["coded"]+=ky
  per_block.append((bi,len(block),a_size,primary_index,len(
   dA),len(coded),groups,qo+ky))
  spread=(qo+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qo/len(coded);kC+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),kC if kC!=int(kC)else
    int(kC)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);n6=set()
   for j in cover:
    pos=iL[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;n6.add(seq[pos])
   for x in n6:
    covering_counts[x]+=1
  if sM:
   for j,v in enumerate(mtf):
    if v==0 and iL[j]is not None:
     covered_counts[seq[iL[j]]]+=1
  sH=[sym for sym,_k,_c in coded]
  if iY:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sH)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=jX(lengths,list(range(iI)))
   bitstr="".join(codes[sym]for sym in sH)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sH or consumed!=ky:
   ok=False
  if sM:
   r8=[];sh=[]
   for sym in got:
    if sym==eob:
     break
    if sN and sym in(0,1):
     sh.append(sym)
     continue
    if sh:
     sy=sum((d+1)*(1<<k)for k,d in enumerate(sh))
     r8.extend([0]*sy);sh=[]
    r8.append(0 if sym==0 else sym-1)
   if sh:
    sy=sum((d+1)*(1<<k)for k,d in enumerate(sh))
    r8.extend([0]*sy)
   lst=list(alphabet);pR=[]
   for idx in r8:
    x=lst[idx];pR.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   pR=[alphabet[sym]for sym in got if sym!=eob]
  if sL:
   starts={}
   for pos,x in enumerate(sorted(pR,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in pR:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   mL=[];idx=primary_index
   for _ in range(len(pR)):
    mL.append(pR[idx]);idx=lf[idx]
   sq=mL[::-1];mC=sq[:-1]
   if sq!=ext:
    ok=False
  else:
   mC=pR
  if mC!=block:
   ok=False
  decoded.extend(mC)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kj),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":r7,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":he,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dy(value):
 return 8*(-(-max(1,value.bit_length())//7))
def sV(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jG=False,qC=4,cO=
 False,cq=True,kq="choice",container_mode=
 "primary",fL=2):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 wlit=max(1,mF(v))if v else 0
 kt=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;kC=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kt):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=j6(chunk,i,window,max_len,overlap,jG)
   g7=ell<min_match
   if lazy and not g7 and i+1<m:
    pz,_dn=j6(chunk,i+1,window,max_len,overlap,jG)
    if pz>=ell+1:
     g7=True
   if g7:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];l4=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=fL+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pT=mF(ell)
    if qC>0 and arg in ring:
     slot=ring.index(arg);charge=4+pT;tkind="rep_match"
    else:
     slot= -1;charge=20+pT;tkind="explicit_match"
    if qC>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qC:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   l4+=charge
  props=8 if(cq or ci==0)else 0;jf=40+props
  hs=l4+32;f3=24;eY=m*wlit
  if kq=="uncompressed":
   choice="uncompressed"
  elif kq=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jf+hs<=f3+
    eY else"uncompressed")
  if cO or ci==0:
   reset="dict+state+props"
  elif cq:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   i6=jf;hD=hs
  else:
   i6=f3;hD=eY;reset="uncompressed"
  chunk_headers+=i6;chunk_payloads+=hD
  sB=(f3+eY-i6-hD)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   i6,hD,sB))
  counts[choice+"_chunk"]+=1;spread=i6/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kH=32/m
   for t in range(m):
    allocated[base+t]+=kH
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;kC+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kC))
    element_bases.append(charge);g1=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(g1):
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
   kC+=hD
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hD,kC))
   element_bases.append(hD)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 ko=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+ko)//8
  )
 varints=(dy(1),dy(unpadded),dy(n)
  )
 nm=8+sum(varints);k9=nm+(-nm)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":ko,"index":k9,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kt),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
d4=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
c6=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
c5=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
ct=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cA(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(d4)-1):
  if d4[idx]<=ml<d4[idx+1]:
   return(257+idx,d4[idx],c6[idx])
 return 285,258,0
def bW(of):
 of=min(max(of,1),32768)
 for idx in range(len(c5)-1):
  if c5[idx]<=of<c5[idx+1]:
   return(idx,c5[idx],ct[idx])
 return(29,c5[29],ct[29])
def mn(lengths):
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
def nf(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jG=False,ki="dynamic",container_mode="primary",
 jh=None,cj=0):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 wlit=max(1,mF(v))if v else 0
 if jh:
  chunks=[seq[i:i+jh]for i in range(0,n,jh)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kC=0;decoded=[];ok=True;pE=tuple(0 for _ in range(286))
 kU=tuple(0 for _ in range(30));pD=tuple(0 for _ in range(19))
 m9=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jh if jh else 0);m=len(chunk)
  eE=gs(set(chunk))
  sym_of={x:i for i,x in enumerate(eE)};raw=[]
  if ki=="stored":
   raw=[]
  elif ki=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=j6(chunk,i,window,max_len,overlap,jG);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pz,_dn=j6(chunk,i+1,window,max_len,overlap,jG
      )
     if pz>=ell+1:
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
    ll_freq[cA(ell)[0]]+=1;dist_freq[bW(arg)[0]]+=1
  if ki!="stored":
   ll_freq[256]+=1
  if ki in("dynamic","static"):
   hp=bu(ll_freq,list(range(286)),15)
   eG=bu(dist_freq,list(range(30)),15)
  elif ki=="fixed":
   hp={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eG={x:5 for x in range(30)}
  else:
   hp={x:0 for x in range(286)};eG={x:0 for x in range(30)}
  rW=[hp[x]for x in range(286)]
  mS=[eG[x]for x in range(30)]
  if ki in("dynamic","static"):
   rle=mn(rW+mS);rp=Counter(sym for sym,_t,_e in rle)
   gV=bu(rp,list(range(19)),7)
   table=sum(gV[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ki=="fixed":
   rle=[];gV={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gV={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pE=tuple(rW);kU=tuple(mS)
   pD=tuple(gV[x]for x in range(19));m9=list(rle)
  l4=0;lG=0;hu=0
  if ki=="stored":
   l4=m*wlit;kC+=l4
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,l4,
    kC))
   element_bases.append(l4)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hp[sym_of[arg]];lG+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cA(ell);dsym,_db,dextra=bW(arg)
     charge=(hp[lsym]+lextra+eG[dsym]+dextra);hu+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     g1=chunk[start:start+ell]
     for x in set(g1):
      covering_counts[x]+=1
     for x in g1:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    l4+=charge;kC+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kC))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pB=(0 if ki=="stored"else hp[256])
  if ki!="stored":
   kC+=pB
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pB,
    kC))
   element_bases.append(pB);counts["eob"]+=1
  if ki=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+l4+pB))%8
  gzip_header=80+cj;trailer=64;fZ=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fZ=0
  hv=(gzip_header+block_header+fZ+l4+
   pB+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=fZ;split["tokens"]+=l4;split["eob"]+=pB
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lG+hu,lG,hu
   ,gzip_header,block_header,fZ,l4,pB,padding,
   trailer,hv))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pE
  ,"dist_lengths":kU,"cl_lengths":pD,"rle":m9,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oB(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jG=False,ki="dynamic",container_mode="primary",
 jh=None,cj=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 wlit=max(1,mF(v))if v else 0
 if jh:
  chunks=[seq[i:i+jh]for i in range(0,n,jh)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kC=0;decoded=[];ok=True;pE=tuple(0 for _ in range(286))
 kU=tuple(0 for _ in range(30));pD=tuple(0 for _ in range(19))
 m9=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jh if jh else 0);m=len(chunk)
  eE=gs(set(chunk))
  sym_of={x:i for i,x in enumerate(eE)};raw=[]
  if ki=="stored":
   raw=[]
  elif ki=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=j6(chunk,i,window,max_len,overlap,jG);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pz,_dn=j6(chunk,i+1,window,max_len,overlap,jG
      )
     if pz>=ell+1:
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
    ll_freq[cA(ell)[0]]+=1;dist_freq[bW(arg)[0]]+=1
  if ki!="stored":
   ll_freq[256]+=1
  if ki in("dynamic","static"):
   hp=bu(ll_freq,list(range(286)),15)
   eG=bu(dist_freq,list(range(30)),15)
  elif ki=="fixed":
   hp={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eG={x:5 for x in range(30)}
  else:
   hp={x:0 for x in range(286)};eG={x:0 for x in range(30)}
  rW=[hp[x]for x in range(286)]
  mS=[eG[x]for x in range(30)]
  if ki in("dynamic","static"):
   rle=mn(rW+mS);rp=Counter(sym for sym,_t,_e in rle)
   gV=bu(rp,list(range(19)),7)
   table=sum(gV[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ki=="fixed":
   rle=[];gV={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gV={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pE=tuple(rW);kU=tuple(mS)
   pD=tuple(gV[x]for x in range(19));m9=list(rle)
  l4=0;lG=0;hu=0
  if ki=="stored":
   l4=m*wlit;kC+=l4
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,l4,
    kC))
   element_bases.append(l4)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hp[sym_of[arg]];lG+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cA(ell);dsym,_db,dextra=bW(arg)
     charge=(hp[lsym]+lextra+eG[dsym]+dextra);hu+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     g1=chunk[start:start+ell]
     for x in set(g1):
      covering_counts[x]+=1
     for x in g1:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    l4+=charge;kC+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kC))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pB=(0 if ki=="stored"else hp[256])
  if ki!="stored":
   kC+=pB
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pB,
    kC))
   element_bases.append(pB);counts["eob"]+=1
  if ki=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+l4+pB))%8
  zlib_header=16+cj;trailer=32;fZ=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fZ=0
  hv=(zlib_header+block_header+fZ+l4+
   pB+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=fZ;split["tokens"]+=l4;split["eob"]+=pB
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lG+hu,lG,hu
   ,zlib_header,block_header,fZ,l4,pB,padding,
   trailer,hv))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pE
  ,"dist_lengths":kU,"cl_lengths":pD,"rle":m9,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def q8(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jG=False,ki="dynamic",container_mode="primary",
 jh=None,cj=0):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 wlit=max(1,mF(v))if v else 0
 if jh:
  chunks=[seq[i:i+jh]for i in range(0,n,jh)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 kC=0;decoded=[];ok=True;pE=tuple(0 for _ in range(286))
 kU=tuple(0 for _ in range(30));pD=tuple(0 for _ in range(19))
 m9=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jh if jh else 0);m=len(chunk)
  eE=gs(set(chunk))
  sym_of={x:i for i,x in enumerate(eE)};raw=[]
  if ki=="stored":
   raw=[]
  elif ki=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=j6(chunk,i,window,max_len,overlap,jG);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pz,_dn=j6(chunk,i+1,window,max_len,overlap,jG
      )
     if pz>=ell+1:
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
    ll_freq[cA(ell)[0]]+=1;dist_freq[bW(arg)[0]]+=1
  if ki!="stored":
   ll_freq[256]+=1
  if ki in("dynamic","static"):
   hp=bu(ll_freq,list(range(286)),15)
   eG=bu(dist_freq,list(range(30)),15)
  elif ki=="fixed":
   hp={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eG={x:5 for x in range(30)}
  else:
   hp={x:0 for x in range(286)};eG={x:0 for x in range(30)}
  rW=[hp[x]for x in range(286)]
  mS=[eG[x]for x in range(30)]
  if ki in("dynamic","static"):
   rle=mn(rW+mS);rp=Counter(sym for sym,_t,_e in rle)
   gV=bu(rp,list(range(19)),7)
   table=sum(gV[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ki=="fixed":
   rle=[];gV={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gV={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pE=tuple(rW);kU=tuple(mS)
   pD=tuple(gV[x]for x in range(19));m9=list(rle)
  l4=0;lG=0;hu=0
  if ki=="stored":
   l4=m*wlit;kC+=l4
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,l4,
    kC))
   element_bases.append(l4)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hp[sym_of[arg]];lG+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cA(ell);dsym,_db,dextra=bW(arg)
     charge=(hp[lsym]+lextra+eG[dsym]+dextra);hu+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     g1=chunk[start:start+ell]
     for x in set(g1):
      covering_counts[x]+=1
     for x in g1:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    l4+=charge;kC+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kC))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pB=(0 if ki=="stored"else hp[256])
  if ki!="stored":
   kC+=pB
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pB,
    kC))
   element_bases.append(pB);counts["eob"]+=1
  if ki=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+l4+pB))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cj if mi==0 else 0;fZ=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   fZ=0
  hv=(local_header+central_directory+eocd+extra+block_header+
   fZ+l4+pB+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=fZ;split["tokens"]+=l4;split["eob"]+=pB
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lG+hu,lG,hu
   ,local_header,block_header,fZ,l4,pB,padding,
   central_directory,eocd,extra,hv))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pE
  ,"dist_lengths":kU,"cl_lengths":pD,"rle":m9,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if ki=="stored"else 8)}
h3=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def ih(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(h3,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fk(header):
 return sum(header)
def qW(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kL=None):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if kL:
  chunks=[seq[i:i+kL]for i in range(0,n,kL)]or[[]]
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
 fy=0;iS=0
 if fmt in("pax","longname"):
  fy=1;iS=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 dD=0;fq=0;eD=0;i6=0;dE=0
 kC=0;decoded=[];ok=True;ha=None;kV=0;qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   qT=m*wlit;data_bytes=dict_bytes+(qT+7)//8;data_bits=qT
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  gS=((data_bytes+511)//512)*512 if data_bytes else 0
  mD=gS-data_bytes
  hdr=ih(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   ha=hdr;kV=data_bytes
  i6+=4096;dE+=8*gS;dD+=data_bits
  fq+=byte_pad;eD+=mD;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=gS//512
  nU.append((ei,m,fmt,data_mode,m,4096,8*gS,8*mD+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   kC+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 pA=8*512*end_blocks
 subtotal_bytes=512*fy+(512 if fy else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in nU)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jn=8*record_bytes;kO=8*iS;m5=len(chunks)
 split={"header_name":800*m5,"header_rest":3296*m5,
  "extra_entry":kO,"data_bits":dD,"dictionary":8*
  dict_bytes*m5 if data_mode=="dictionary"else 0,"byte_padding":
  fq,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in nU)),"end_blocks":pA,"record_padding":
  jn}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dD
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
 checksum=fk(ha)if ha else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":m5,
  "chunk_size":kL or 0,"window":blocking,"per_chunk":tuple(
  nU),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dE,"packed_bytes":
  dE//8,"metadata":{"bytes":total_bytes,"pack":m5,
  "unpack":end_blocks,"files":m5+fy,"name_bytes":len(
  name)},"lit_bits":dD,"rep_bits":fq,"exp_bits":
  split["block_padding"],"uncomp_bits":jn,"files":m5+
  fy,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":kV,
  "data_blocks_bytes":((kV+511)//512)*512 if kV else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
ga=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def ge(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mk(fmt,k5,qf):
 total=k5+qf+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eo(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def mO(seq,fmt="newc",trailer=True,archive_block=512,nN=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kL=None):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if kL:
  chunks=[seq[i:i+kL]for i in range(0,n,kL)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  name=b"x"
 elif nN=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 dD=0;fq=0;kC=0;decoded=[];ok=True;qv=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 kW=();kV=0;iW=0;eI=0;subtotal_bytes=0
 def iS(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def ms(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=iS(kind)
  hdr,_vals=ge(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mk(fmt,len(hdr),len(ename));dpad=eo(fmt,len(edata))
  sJ=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sJ
  subtotal_bytes+=sJ;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  ms(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  hdr,vals=ge(name,data_bytes,fmt=fmt,check=check)
  npad=mk(fmt,len(hdr),len(name));dpad=eo(fmt,data_bytes)
  if ei==0:
   kW=vals;kV=data_bytes;iW=check;eI=dpad
  r0=6 if fmt!="binary"else 2;split["header_magic"]+=8*r0
  split["header_fields"]+=8*(len(hdr)-r0);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  iO=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=iO
  dD+=data_bits;fq+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nU.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 if extra_entry=="hardlink":
  ms("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=ge(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mk(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  ik=(-subtotal_bytes)%archive_block
 else:
  ik=0
 split["archive_padding"]=8*ik;total=sum(split.values())
 hD=dD
 if container_mode=="data_only":
  total=hD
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
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);m5=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  m5,"chunk_size":kL or 0,"window":archive_block,
  "per_chunk":tuple(nU),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(kV+eI),
  "packed_bytes":kV+eI,"metadata":{"bytes":
  total_bytes,"pack":m5,"unpack":1 if trailer else 0,"files":
  m5+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dD,"rep_bits":fq,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  m5+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":iW,"check_hex":"%08x"%iW,
  "data_bytes":kV,"data_padded_bytes":kV+eI,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":ik,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":kW,
  "header_hex":tuple("%08x"%x for x in kW),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":nU[0][5]//8 if nU else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jL=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mh=b"!<arch>\n";dX=b"!<thin>\n"
def jV(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gc(data_bytes):
 return data_bytes%2
def rj(seq,fmt="primary",nN="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kL=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if kL:
  chunks=[seq[i:i+kL]for i in range(0,n,kL)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="x/"
 elif nN=="no_slash":
  member_name="identifiers"
 elif nN=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 dD=0;fq=0;kC=0;decoded=[];ok=True;qv=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 kW=();fC=();kV=0;eI=0;kQ=()
 fz=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mt(jF):
  nonlocal kQ,fz
  hdr,vals,renders=jV("//",len(jF),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gc(len(jF));sJ=60+len(jF)+dpad
  split["extra_member"]+=8*sJ;counts["extra_member"]+=1;kQ=vals
  fz=renders
 if fmt=="gnu"or nN=="long":
  mt((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=jV("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;kQ=vals
  fz=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
   name_field="#1/11";lX=data_bytes+11;split["extra_member"]+=88
   dpad=gc(lX)
  elif fmt=="gnu"or nN=="long":
   name_field="/0";lX=data_bytes;dpad=gc(data_bytes)
  else:
   name_field=member_name;lX=data_bytes;dpad=gc(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=jV(name_field,lX,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   kW=vals;fC=renders;kV=data_bytes;eI=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dD+=data_bits
  fq+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  nU.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 total=sum(split.values());hD=0 if fmt=="thin"else dD
 if container_mode=="data_only":
  total=hD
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
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);m5=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  m5,"chunk_size":kL or 0,"window":68,"per_chunk":tuple(
  nU),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else kV)+
  eI),"packed_bytes":(0 if fmt=="thin"else kV)+
  eI,"metadata":{"bytes":total_bytes,"pack":m5,
  "unpack":extra_n,"files":m5+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dD,"rep_bits":fq,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":m5+
  extra_n,"extra_n":extra_n,"archive_blocks":m5+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":kV,"check_hex":str(
  kV).ljust(10),"data_bytes":kV,"data_padded_bytes":
  kV+eI,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":eI,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":kW,
  "header_hex":fC,"trailer_vals":kQ,"trailer_hex":
  fz,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
d9=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
c7=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mr(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gr(value):
 return len(mr(value))
def ka(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def j9(fields):
 size=len(fields);body=mr(size)+fields;crc=ka(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dr(solid=False):
 fields=(mr(1)+mr(0)+mr(1 if solid else 0))
 return j9(fields)
def eu():
 fields=(mr(5)+mr(0)+mr(0))
 return j9(fields)
def dq(name,data_bytes,q1=None):
 if q1 is None:
  q1=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,q1,32,0,2,len(name_b))
 fields=b"".join(mr(x)for x in vals)+name_b;block,crc,size=j9(fields)
 renders=tuple(tuple(mr(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gr(size)),("type",1),(
  "header_flags",1),("data_size",gr(data_bytes)),("file_flags",
  1),("unpacked_size",gr(q1)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gr(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qz(seq,rar4=False,solid=False,extra_block=None,nN=
 "primary",container_mode="primary",data_mode="wlit",kL=None,
 fY=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if kL or fY:
  size=kL or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="x"
 elif nN=="long":
  member_name="a"*101
 elif nN=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 dD=0;fq=0;kC=0;decoded=[];ok=True;qv=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 iU={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*iU[extra_block];counts["extra_member"]+=1
 first={};sS=len(chunks)if fY else 1;oa=7 if rar4 else 8
 lA=13 if rar4 else 8;split["signature"]+=8*oa*sS
 split["main_header"]+=8*lA*sS;split["end_header"]+=64*sS
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  directory=nN=="directory";stored=0 if directory else data_bytes
  q1=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dq(member_name,stored,
   q1)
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
  dD+=data_bits;fq+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nU.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 total=sum(split.values())
 hD=0 if nN=="directory"else dD
 if container_mode=="data_only":
  total=hD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  mV=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in mV)
  for k in mV:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);m5=len(chunks);total_bytes=total//8
 main_block,main_crc,lC=dr(solid)
 m3,rF,m4=eu()
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  m5,"chunk_size":(kL or 4096)if(kL or
  fY)else 0,"window":51,"per_chunk":tuple(nU),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":m5,"unpack":extra_n,
  "files":m5+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dD,"rep_bits":fq,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":m5+extra_n,"extra_n"
  :extra_n,"archive_blocks":m5+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mr(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+m5+extra_n+(2*(sS-1)if fY else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,lC,rF,m4),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,m4,rF),
  "trailer_hex":tuple(tuple(mr(x))for x in(5,0,0)),"magic":
  c7 if rar4 else d9,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dY=tuple(b"MSCF")
def oU(value):
 return int(value).to_bytes(2,"little")
def oV(value):
 return int(value).to_bytes(4,"little")
def pe(seq,f2=0,reserved_area=False,nW=False,
 set_id=0,nl=0,nN="primary",container_mode="primary",
 data_mode="wlit",kL=None,iZ=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL or iZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="x"
 elif nN=="long":
  member_name="a"*101
 elif nN=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=nN=="directory";files=len(chunks)
 folders=files if iZ else 1
 iS=12 if reserved_area else 24 if nW else 0
 extra_n=1 if reserved_area else 2 if nW else 0
 flags=0x0004 if reserved_area else 0x0003 if nW else 0
 coff_files=36+iS+8*folders;gU=16+len(member_name)+1
 data_start=coff_files+gU*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nU=[];kr=[];dD=0
 fq=0;kC=0;decoded=[];ok=True;qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dD+=data_bits;fq+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nU.append((ei,m,"cab",data_mode,m,8*gU,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 total_blocks=sum(r["blocks"]for r in kr)
 hO=sum(r["stored"]for r in kr)
 total_bytes=data_start+hO+8*total_blocks;folder_starts=[]
 cursor=data_start
 if iZ:
  for row in kr:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bD=[r["blocks"]for r in kr]if iZ else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if nW else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dD,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fq}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hD=0 if directory else dD
 if container_mode=="data_only":
  total=hD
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
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0]
 iX=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nl,folder_starts[0],total_blocks,f2,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(oV(total_bytes)),tuple(oV(
  coff_files)),tuple(oV(folder_starts[0])),tuple(oU(
  total_blocks)),tuple(oU(f2)),tuple(oV(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(nU)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oV(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hO,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,iX,iX,first["blocks"]),
  "trailer_hex":(tuple(oV(0)),tuple(oU(iX)),tuple(
  oU(iX))),"magic":dY,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":gU,
  "trailer_padded":8,"member_name":member_name,"end_magic":(f2
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bD),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rb=(0x60,0xEA)
def oS(value):
 return int(value).to_bytes(2,"little")
def oT(value):
 return int(value).to_bytes(4,"little")
def oR(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def o7(seq,method=0,na=None,extended=False,dz=0
 ,file_comment=0,nN="primary",container_mode="primary",data_mode=
 "wlit",kL=None):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="x"
 elif nN=="long":
  member_name="a"*101
 elif nN=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gF="identifiers.arj";directory=nN=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lB={"volume":0x04,"chapter":0x08}.get(na,0)
 file_flags=0x01 if na=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if dz else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gF)+1+dz+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nU=[];kr=[];dD=0
 fq=0;kC=0;decoded=[];ok=True;qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dD+=data_bits;fq+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nU.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 hO=sum(r["stored"]for r in kr)
 total_bytes=main_block+files*file_block+hO+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gF),"main_name_nul":8
  ,"main_comment":8*dz,"main_comment_nul":8,"main_crc":32,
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
  directory else dD,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fq,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hD=0 if directory else dD
 if container_mode=="data_only":
  total=hD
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
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0];archive_blocks=files+2
 lz=(oS(0xEA60)+oS(30)+bytes([30,11,1,2,lB,0,
  2,0])+oT(0)+oT(0)+oT(total_bytes)+oT(0)+
  oS(0)+oS(0)+bytes([0,0]))
 assert len(lz)==34
 main_crc=oR(lz+gF.encode()+b"\x00"+b"c"*
  dz+b"\x00")
 kS=(oS(0xEA60)+oS(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+oT(0)+oT(first["stored"])+
  oT(first["stored"])+oT(oR(first["payload"]))+oS
  (0)+oS(0x20)+oS(0))
 assert len(kS)==34
 file_crc=oR(kS+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lB,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  oR(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lz),tuple(gF.encode()),(0,),tuple(
  oT(main_crc)),tuple(kS),tuple(member_name.encode()),(0,),
  tuple(oT(file_crc)),tuple(oS(0xEA60)+oS(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(nU),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oT(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hO,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lB,file_flags),"trailer_hex":(
  tuple(oS(0xEA60)),tuple(oS(0)),tuple(oT(main_crc))),
  "magic":rb,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lB,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
h0="-lh0-"
def oZ(value):
 return int(value).to_bytes(2,"little")
def o0(value):
 return int(value).to_bytes(4,"little")
def j5(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def fc(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def pV(seq,method="-lh0-",level=1,fx=None,nN=
 "primary",container_mode="primary",data_mode="wlit",kL=None):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="x"
 elif nN=="long":
  member_name="a"*101
 elif nN=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=nN=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fc(fx)
 extra_n=1 if fx else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cl=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 kr=[];dD=0;fq=0;kC=0;decoded=[];ok=True
 qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dD+=data_bits;fq+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nU.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 hO=sum(r["stored"]for r in kr)
 total_bytes=files*header_block+hO+1;rN=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rN*files,"os_id":8*rN*files,"extended_size":16*rN*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dD,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fq,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hD=0 if directory else dD
 if container_mode=="data_only":
  total=hD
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
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0];archive_blocks=files+1
 crc16=j5(first["payload"])
 body=(method.encode()+o0(first["stored"])+o0(first["stored"]
  )+o0(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(oZ(crc16)+b"U"+oZ(len(extended_data)))
 assert len(body)==cl;checksum=sum(body)%256
 lX=(oZ(cl)if level==2 else bytes([
  cl]))
 header_bytes=(lX+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cl,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(lX),(checksum,),tuple(method.encode()),tuple(
  o0(first["stored"])),tuple(member_name.encode()),tuple(oZ(
  crc16)),(0x55,)if level else(),tuple(oZ(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(nU),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hO,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  oZ(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
hW=2;hV=0x1A
def oP(value):
 return int(value).to_bytes(2,"little")
def oQ(value):
 return int(value).to_bytes(4,"little")
def jW(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def o6(seq,method=2,nN="primary",container_mode="primary",
 data_mode="wlit",kL=None):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="x"
 elif nN=="long13":
  member_name="a"*13
 elif nN=="truncated":
  member_name=("a"*101)[:13]
 elif nN=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kR=member_name[:13];sd=13-len(kR)
 directory=nN=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nU=[];kr=[];dD=0
 fq=0;kC=0;decoded=[];ok=True;qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dD+=data_bits;fq+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nU.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 hO=sum(r["stored"]for r in kr)
 total_bytes=files*header_block+hO+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kR)*
  files,"nul_padding":8*sd*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dD,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fq,
  "end_marker":16}
 total=sum(split.values());hD=0 if directory else dD
 if container_mode=="data_only":
  total=hD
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
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0];archive_blocks=files+1
 crc16=jW(first["payload"]);field=kR.encode()+bytes(sd)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+oQ(first["stored"])+
  oP(0x0021)+oP(0)+oP(crc16)+oQ(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kR,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kR),sd,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(oQ(first["stored"
  ])),tuple(oP(0x0021)),tuple(oP(crc16)),tuple(oQ(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(nU),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hO,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sd,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(oP(crc16))),"magic":(
  0x1A,method),"namesize":len(kR),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kR),sd),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
h4=0;oM=0xFDC4A7DC
def o3(value):
 return int(value).to_bytes(2,"little")
def o4(value):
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
def ke(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def q9(seq,method=0,nN="primary",container_mode="primary",
 data_mode="wlit",kL=None,dz=0,fv=0,
 sR=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="x"
 elif nN=="long13":
  member_name="a"*13
 elif nN=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kR=member_name[:13];sd=13-len(kR);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if dz else 0)+(1 if fv else 0)+(1 if
  sR else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nU=[];kr=[];dD=0
 fq=0;kC=0;decoded=[];ok=True;qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dD+=data_bits;fq+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nU.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 hO=sum(r["stored"]for r in kr)
 iS=dz+files*(fv+sR)
 total_bytes=archive_block_bytes+dz+files*header_block+iS\
  -dz+hO
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kR)*files,
  "nul_padding":8*sd*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  iS,"data_bits":0 if directory else dD,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fq}
 total=sum(split.values());hD=0 if directory else dD
 gE=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 kK=tuple(k for k in split if k not in gE and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gE)
  for k in gE:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in kK)
  for k in kK:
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
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0];archive_blocks=files+1
 crc16=kd(first["payload"]);field=kR.encode()+bytes(sd)
 assert len(field)==13;first_offset=archive_block_bytes+dz;offsets=[]
 pos=first_offset
 for r in kr:
  offsets.append(pos);pos+=header_block+sR+fv+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kd(first["payload"])
 crc32=ke(first["payload"])
 bA=archive_block_bytes if dz else 0
 ce=(offsets[0]+header_block+sR if fv else
  0)
 next_offset=offsets[1]if files>1 else 0
 fp=(o4(oM)+o4(first_offset)+o4(0)+
  bytes([2,10])+o4(bA)+o3(dz)+
  bytes(12)+bytes(2))
 assert len(fp)==34
 iO=(o4(oM)+o4(next_offset)+o4(offsets[0
  ])+o3(0x0021)+o3(0)+o3(crc16)+o4(first["stored"
  ])+o4(first["stored"])+bytes([2,10,deleted,0])+o4(
  ce)+o3(fv)+field+bytes([sR,0])+
  o4(crc32)+bytes(1))
 assert len(iO)==header_block;header_bytes=fp+iO
 checksum=crc16
 header_vals=(oM,first_offset,0,2,10,bA,
  dz,12,oM,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,ce,
  fv,kR,sR,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kR),sd,13,method)
 header_hex=(tuple(o4(oM)),tuple(o4(first_offset)),
  tuple(o4(0)),(2,),(10,),tuple(o4(bA)),
  tuple(o3(dz)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (o4(oM)),tuple(o4(next_offset)),tuple(o4(
  offsets[0])),tuple(o3(0x0021)),tuple(o3(0)),tuple(o3(
  crc16)),tuple(o4(first["stored"])),tuple(o4(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(o4(ce)),tuple(
  o3(fv)),tuple(field),(sR,),(0,),tuple(o4(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(nU),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sd,files)
  ,"trailer_hex":((0,),tuple(field),tuple(o3(crc16))),"magic":(
  oM,),"namesize":len(kR),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kR),sd),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jQ=b"PACK"
def o1(value):
 return int(value).to_bytes(4,"little")
def qt(seq,nN="primary",container_mode="primary",data_mode=
 "wlit",kL=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="x"
 elif nN=="long56":
  member_name="a"*56
 elif nN=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kR=member_name[:56];sd=56-len(kR);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 kr=[];dD=0;fq=0;kC=0;decoded=[];ok=True
 qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dD+=data_bits;fq+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nU.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 hO=sum(r["stored"]for r in kr);iS=0
 total_bytes=archive_block_bytes+hO+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kR)*files,"nul_padding":8*sd*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dD,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fq}
 total=sum(split.values());hD=dD
 gE=("magic","directory_offset","directory_length")
 kK=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gE)
  for k in gE:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kK)
  for k in kK:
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
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0];archive_blocks=files+1
 field=kR.encode()+bytes(sd);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kr:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kr:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fp=(jQ+o1(dir_offset)+o1(dir_length))
 assert len(fp)==12
 iO=(field+o1(offsets[0])+o1(first["stored"]))
 assert len(iO)==header_block;header_bytes=fp+iO
 header_vals=("PACK",dir_offset,dir_length,kR,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kR),sd,56,0,layout,data_mode)
 header_hex=(tuple(jQ),tuple(o1(dir_offset)),tuple(o1
  (dir_length)),tuple(field),tuple(o1(offsets[0])),tuple(o1(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(nU),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sd,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kR),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kR),sd),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
jS=b"PWAD"
def o2(value):
 return int(value).to_bytes(4,"little")
def q3(seq,nN="primary",ly="primary",container_mode=
 "primary",data_mode="wlit",kL=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="X"
 elif nN=="lower":
  member_name="identifi"
 elif nN=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kR=member_name[:8];sd=8-len(kR)
 magic=b"IWAD"if ly=="iwad"else jS;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 kr=[];dD=0;fq=0;kC=0;decoded=[];ok=True
 qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dD+=data_bits;fq+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nU.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 hO=sum(r["stored"]for r in kr);iS=0
 total_bytes=archive_block_bytes+hO+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kR)*files,"nul_padding":8*
  sd*files,"extra_entry":0,"data_bits":dD,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fq}
 total=sum(split.values());hD=dD
 gE=("magic","numlumps","infotableofs")
 kK=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gE)
  for k in gE:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kK)
  for k in kK:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0];archive_blocks=files+1
 field=kR.encode()+bytes(sd);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kr:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kr:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fp=(magic+o2(files)+o2(dir_offset))
 assert len(fp)==12
 iO=(o2(offsets[0])+o2(first["stored"])+field)
 assert len(iO)==header_block;header_bytes=fp+iO
 header_vals=(magic.decode(),files,dir_offset,kR,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kR),sd,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(o2(files)),tuple(o2(
  dir_offset)),tuple(o2(offsets[0])),tuple(o2(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(nU),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sd,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kR),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kR),sd),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
d0=b"KenSilverman"
def oW(value):
 return int(value).to_bytes(4,"little")
def pI(seq,nN="primary",qQ="primary",container_mode=
 "primary",data_mode="wlit",kL=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="X.DAT"
 elif nN=="lower":
  member_name="identifi.dat"
 elif nN=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kR=member_name[:12];sd=12-len(kR)
 signature=b"kensilverman"if qQ=="lower_sig"else d0;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 kr=[];dD=0;fq=0;kC=0;decoded=[];ok=True
 qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dD+=data_bits;fq+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nU.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 hO=sum(r["stored"]for r in kr);iS=0
 total_bytes=archive_block_bytes+hO+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kR)*files
  ,"nul_padding":8*sd*files,"size":32*files,"extra_entry":0,
  "data_bits":dD,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fq}
 total=sum(split.values());hD=dD
 gE=("signature","numfiles");kK=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gE)
  for k in gE:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kK)
  for k in kK:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0];archive_blocks=files+1
 field=kR.encode()+bytes(sd);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in kr:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in kr:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fp=(signature+oW(files));assert len(fp)==16
 iO=(field+oW(first["stored"]));assert len(iO)==header_block
 header_bytes=fp+iO
 header_vals=(signature.decode(),files,dir_offset,kR,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kR),sd,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oW(files)),tuple(oW(
  dir_offset)),tuple(field),tuple(oW(first["stored"])),tuple(
  oW(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(nU),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sd,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kR),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kR),sd),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
d5=b"DHF"
def oX(value):
 return int(value).to_bytes(4,"little")
def pL(seq,nN="primary",qQ="primary",container_mode=
 "primary",data_mode="wlit",kL=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 size=kL
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nN=="short":
  member_name="X.DAT"
 elif nN=="lower":
  member_name="identifiers.d"
 elif nN=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kR=member_name[:13];sd=13-len(kR)
 signature=b"dhf"if qQ=="lower_sig"else d5;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nU=[]
 kr=[];dD=0;fq=0;kC=0;decoded=[];ok=True
 qv=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;og=(data_bits+7)//8;data_bytes=dict_bytes+og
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
  kr.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dD+=data_bits;fq+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nU.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
   elements.append((len(elements)+1,ei,"literal",qv+t+1,1,(x,index[
    x]),charge,kC))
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
  qv+=m
 hO=sum(r["stored"]for r in kr);iS=0
 total_bytes=archive_block_bytes+hO+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kR)*files
  ,"nul_padding":8*sd*files,"size":32*files,"extra_entry":0,
  "data_bits":dD,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fq}
 total=sum(split.values());hD=dD
 gE=("signature","numfiles");kK=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gE)
  for k in gE:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kK)
  for k in kK:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kr[0];archive_blocks=files+1
 field=kR.encode()+bytes(sd);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in kr:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in kr:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fp=(signature+oX(files));assert len(fp)==7
 iO=(field+oX(first["stored"]));assert len(iO)==header_block
 header_bytes=fp+iO
 header_vals=(signature.decode(),files,dir_offset,kR,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kR),sd,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oX(files)),tuple(oX(
  dir_offset)),tuple(field),tuple(oX(first["stored"])),tuple(
  oX(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(nU),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hO,"packed_bytes":hO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dD,"rep_bits":
  fq,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sd,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kR),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kR),sd),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
hZ=b"(This file must be converted with BinHex 4.0)"
e2=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(e2)==64;assert len(hZ)==45
def j1(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def df(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gj(data):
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
def j2(data,qL):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qL and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pM(seq,im="primary",line_mode="lf",wrap=64,nN=
 "primary",on="primary",fU="empty",qK="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if nN=="short":
  member_name="X.DAT"
 elif nN=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 om="BINA"if on=="bina_muse"else"TEXT"
 ru="MUSE"if on=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qE=payload if fU=="copy"else b"";name_bytes=member_name.encode()
 k6=(bytes([len(name_bytes)])+name_bytes+bytes([0])+om.
  encode()+ru.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qE).to_bytes(4,"big"))
 k2=j1(k6);pr=j1(payload)
 hH=j1(qE);header=k6+k2.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pr.to_bytes(2,"big")+qE+hH.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=k6+payload+qE
 else:
  binary=(header+payload+pr.to_bytes(2,"big")+qE+hH
   .to_bytes(2,"big"))
 gP=len(binary)
 if qK=="run":
  rle,escaped=gj(binary)
 else:
  rle,escaped=df(binary)
 n5=len(rle);encoded_chars=(8*n5+5)//6
 qr=encoded_chars*6-8*n5
 acc=int.from_bytes(rle,"big")<<qr if n5 else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(e2[(acc>>shift)&63])
 rE="".join(chars).encode();assert len(rE)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rE[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lg=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=hZ
 if im in("no_banner","banner_excluded"):
  io=b"";il=0;eB=0
 elif im=="banner_no_lf":
  io=banner;il=8*len(banner);eB=0
 else:
  io=banner+eol;il=8*len(banner);eB=8*len(eol)
 if im=="colons_lfs_excluded":
  text=banner+rE
  split={"banner":il,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(io+b":"+body+b":"+eol)
  split={"banner":il,"banner_lf":eB,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lg,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if im not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if im=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif im=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if im!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rE:
   ok=False
  rev={c:i for i,c in enumerate(e2)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qr and value&((1<<qr)-1):
   ok=False
  qJ=(value>>qr).to_bytes(n5,"big")if n5 else b""
  if qJ!=rle:
   ok=False
  iz=j2(qJ,qK=="run")
  if iz!=binary:
   ok=False
  if container_mode=="no_header":
   fork=iz[:data_bytes]if iz else b""
   rest=iz[data_bytes:]if iz else b""
   if len(rest)!=4+len(qE):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pr:
    ok=False
   elif rest[2:2+len(qE)]!=qE:
    ok=False
   elif int.from_bytes(rest[2+len(qE):],"big")!=hH:
    ok=False
  elif container_mode=="no_crcs":
   fork=iz[len(k6):len(k6)+data_bytes]if iz else b""
   if iz[:len(k6)]!=k6:
    ok=False
  else:
   if iz[:len(header)]!=header:
    ok=False
   fork=iz[len(header):len(header)+data_bytes]if iz else b""
   tail=iz[len(header)+data_bytes:]if iz else b""
   if len(tail)!=4+len(qE):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pr:
    ok=False
   elif tail[2:2+len(qE)]!=qE:
    ok=False
   elif int.from_bytes(tail[2+len(qE):],"big")!=hH:
    ok=False
   if j1(k6)!=k2:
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
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(hZ.decode(),member_name,0,om,ru,0,
  data_bytes,len(qE),k2,pr,hH,gP,
  n5,escaped,encoded_chars,lg,qr,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(om.encode()),tuple(ru.
  encode()),tuple(k2.to_bytes(2,"big")),tuple(pr.to_bytes(2
  ,"big")),tuple(hH.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qE)),("encoded_chars",encoded_chars),("lines"
  ,lg))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":nU,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*n5,"packed_bytes":n5,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":i6,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gP,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gP,"archive_pad_bytes":qr,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(k2,pr,
  hH,escaped),"trailer_hex":(tuple(k2.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(hZ.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lg,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rE}
def b8(data,oz):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oz=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def b7(chars,oz):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oz=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def q2(seq,nV="644",nN="primary",line_mode="lf",
 oz="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if nN=="short":
  member_name="X.DAT"
 elif nN=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nV;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 i8=f"begin {perm} {member_name}";i7=i8.encode()+eol
 oy=b"`"if oz=="backtick"else b" ";zero_line=oy+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lI=len(chunks);fu=[];nd=0;space_count=0;kE=[]
 for chunk in chunks:
  enc,pad,spaces=b8(chunk,oz);nd+=pad
  space_count+=spaces;fu.append(enc)
  if container_mode=="length_excluded":
   kE.append(enc)
  else:
   kE.append(bytes([32+len(chunk)])+enc)
 rE=b"".join(fu);encoded_chars=len(rE)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qg=container_mode in("no_header_end","header_end_excluded")
 kY=b""if qg else i7;kZ=b""if qg else end_line
 body=b"".join(line+eol for line in kE)
 text=kY+body+zero_line+kZ
 split={"header":0 if qg else 8*len(i8),"header_lf":0 if
  qg else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lI,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lI,"zero_line":8*len(zero_line),
  "end_line":0 if qg else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hC=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oy:
    length=raw[0]-32;rD=4*((length+2)//3)
    kp=b7(raw[1:1+rD],oz)
    if kp is None or length<1:
     ok=False
     break
    parts.append(kp[:length]);raw=raw[1+rD:]
   if raw!=oy:
    ok=False
   hC=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oy:
    ok=False;dC=lines
   else:
    dC=lines[:-1]
   if len(dC)!=lI:
    ok=False
   parts=[]
   for line in dC:
    if container_mode=="length_excluded":
     kp=b7(line,oz)
     if kp is None:
      ok=False;kp=b""
     parts.append(kp)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kp=b7(line[1:],oz)
     if kp is None:
      ok=False;kp=b""
     parts.append(kp[:length])
   hC=b"".join(parts)
   if container_mode=="length_excluded":
    hC=hC[:data_bytes]
  if hC!=payload:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"uue",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,int(perm),oz,chunk_size,
  data_bytes,lI,len(i7),encoded_chars,nd,byte_pad
  ,len(text),lI,lI,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(i8.encode()),tuple(oy),tuple(b"end"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("chunks",
  lI),("encoded_chars",encoded_chars),("length_chars",lI)
  ,("text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nU,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nd,"archive_pad_bytes":nd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lI,encoded_chars,nd,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"crc32":0,
  "archive_block_bytes":len(i7)+len(zero_line)+len(end_line),
  "dir_offset":len(i7),"dir_length":lI,"offsets":(len(
  i7),),"header_bytes":i7,"uue_text":text,"uue_data":
  payload,"uue_encoded":rE}
f7=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def ca(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jK=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jK+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(f7[group])
 return bytes(out),pad,jK
def b9(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in f7:
    group=f7.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def q5(seq,nV="644",nN="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if nN=="short":
  member_name="X.DAT"
 elif nN=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nV;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 i8=f"begin {perm} {member_name}";i7=i8.encode()+eol
 oy=b" "if alphabet_mode=="uue"else b"+";zero_line=oy+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lI=len(chunks);fu=[];nd=0;zero_count=0;kE=[]
 for chunk in chunks:
  enc,pad,zeros=ca(chunk,alphabet_mode);nd+=pad
  zero_count+=zeros;fu.append(enc)
  if container_mode=="length_excluded":
   kE.append(enc)
  else:
   if alphabet_mode=="uue":
    jc=bytes([32+len(chunk)])
   else:
    jc=f7[len(chunk):len(chunk)+1]
   kE.append(jc+enc)
 rE=b"".join(fu);encoded_chars=len(rE)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qg=container_mode in("no_header_end","header_end_excluded")
 kY=b""if qg else i7;kZ=b""if qg else end_line
 body=b"".join(line+eol for line in kE)
 text=kY+body+zero_line+kZ
 split={"header":0 if qg else 8*len(i8),"header_lf":0 if
  qg else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lI,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lI,"zero_line":8*len(zero_line),
  "end_line":0 if qg else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hC=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oy:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in f7:
     length=f7.index(raw[0])
    else:
     length= -1
    rD=4*((length+2)//3)
    kp=b9(raw[1:1+rD],alphabet_mode)
    if kp is None or length<1:
     ok=False
     break
    parts.append(kp[:length]);raw=raw[1+rD:]
   if raw!=oy:
    ok=False
   hC=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oy:
    ok=False;dC=lines
   else:
    dC=lines[:-1]
   if len(dC)!=lI:
    ok=False
   parts=[]
   for line in dC:
    if container_mode=="length_excluded":
     kp=b9(line,alphabet_mode)
     if kp is None:
      ok=False;kp=b""
     parts.append(kp)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in f7:
      length=f7.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kp=b9(line[1:],alphabet_mode)
     if kp is None:
      ok=False;kp=b""
     parts.append(kp[:length])
   hC=b"".join(parts)
   if container_mode=="length_excluded":
    hC=hC[:data_bytes]
  if hC!=payload:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"xxe",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lI,len(i7),encoded_chars,nd,byte_pad
  ,len(text),lI,lI,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(i8.encode()),tuple(oy),tuple(b"end"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("chunks",
  lI),("encoded_chars",encoded_chars),("length_chars",lI)
  ,("text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nU,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nd,"archive_pad_bytes":nd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lI,encoded_chars,nd,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"crc32":0,
  "archive_block_bytes":len(i7)+len(zero_line)+len(end_line),
  "dir_offset":len(i7),"dir_length":lI,"offsets":(len(
  i7),),"header_bytes":i7,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rE,"xxe_alphabet":f7}
def gD(payload,line_size,iQ,container_mode):
 pn={0,10,13,61}
 if iQ=="tab":
  pn=pn|{9}
 emitted=bytearray();op=0;rI=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;o8=len(emitted)%line_size==0
  li=(o8 and c in(32,46)and iQ!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);op+=1
  elif c in pn or li:
   emitted.append(61);emitted.append((c+64)%256);rI+=1
   if li and c not in pn:
    line_start_escapes+=1
  else:
   emitted.append(c);op+=1
 return(bytes(emitted),op,rI,line_start_escapes)
def bp(emitted,container_mode):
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
def ow(seq,line_size=128,nN="primary",line_mode="crlf",
 iQ="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gs(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mF(v))if v else 0
 if nN=="short":
  member_name="X.DAT"
 elif nN=="lower":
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
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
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
  i8=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  i8=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 i1=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  i1+=f" pcrc32={crc32:08x}"
 i7=i8.encode()+eol;i0=i1.encode()+eol
 emitted,op,rI,line_start_escapes=gD(payload,
  line_size,iQ,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"unescaped_bytes":8*op,
  "escape_introducers":8*(rI-line_start_escapes),"escaped_bytes":8*(
  rI-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*nP,"footer":0 if qg else 8
  *len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   if f"size={data_bytes}"not in i8:
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   if f"crc32={crc32:08x}"not in i1:
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;n2=len(emitted)
   while n2>0:
    take=min(line_size,n2);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);n2-=take
   if pos!=len(raw):
    ok=False
   g8=b"".join(parts)
  elif not eol:
   g8=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g8=b"".join(rows)
  if g8!=emitted:
   ok=False
  hC=bp(g8,container_mode)
  if hC is None:
   ok=False;hC=b""
  if hC!=payload:
   ok=False
  if binascii.crc32(hC)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"yenc",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,iQ,line_size,
  data_bytes,nP,len(i7),len(emitted),rI,byte_pad,len
  (text),op,nP,len(emitted),len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"=yend"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("emitted_bytes",len(emitted)),("escape_count",rI),(
  "text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rI,"archive_pad_bytes":rI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(emitted),rI,
  line_start_escapes),"trailer_hex":(tuple(i0),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(i7),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(i7),
  "main_block":len(i7),"file_block":len(i7),"crc32":
  crc32,"archive_block_bytes":len(i7)+len(i0),
  "dir_offset":len(i7),"dir_length":nP,"offsets":(len(
  i7),),"header_bytes":i7,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oJ=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
oK=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def eg(payload,alphabet_mode,hB,container_mode):
 alphabet=oK if alphabet_mode=="urlsafe"else oJ;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kD=len(chars);lN=(-kD)%4
 if hB=="none"or container_mode=="padding_excluded":
  nR=0
 else:
  nR=lN
 rE=("".join(chars)+"="*nR).encode()
 return rE,kD,nR
def aX(rE,alphabet_mode):
 alphabet=oK if alphabet_mode=="urlsafe"else oJ
 try:
  text=rE.decode("ascii")
 except Exception:
  return None
 qS=text.rstrip("=");nR=len(text)-len(qS)
 if nR>2 or"="in qS:
  return None
 if nR and len(text)%4:
  return None
 if len(qS)%4==1:
  return None
 if any(c not in alphabet for c in qS):
  return None
 padded=qS+"="*((-len(qS))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iv(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,nR=eg(payload,alphabet_mode,
  hB,container_mode)
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"encoded_data_chars":8*kD,
  "padding_chars":8*nR,"encoded_line_crlfs":8*len(eol)*nP,
  "footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=aX(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"base64",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,len(rE),len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("padding_count",nR),(
  "text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"base64_text":text,"base64_data":payload,"base64_encoded":
  rE}
oH=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oF=("0123456789ABCDEFGHIJKLMNOPQRSTUV");mj={0:0,1:2,2:4,3:5,4:7,5:8}
oG={0:0,2:6,4:4,5:3,7:1}
def ec(payload,alphabet_mode,hB,container_mode):
 alphabet=oF if alphabet_mode=="hex"else oH;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mj[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kD=len(chars);lN=(-kD)%8
 if hB=="none"or container_mode=="padding_excluded":
  nR=0
 else:
  nR=lN
 rE=("".join(chars)+"="*nR).encode()
 return rE,kD,nR
def aT(rE,alphabet_mode):
 alphabet=oF if alphabet_mode=="hex"else oH
 try:
  text=rE.decode("ascii").upper()
 except Exception:
  return None
 qS=text.rstrip("=");nR=len(text)-len(qS)
 if"="in qS:
  return None
 rem=len(qS)%8
 if rem not in oG:
  return None
 if nR and(len(text)%8 or nR!=oG[rem]):
  return None
 if any(c not in alphabet for c in qS):
  return None
 padded=qS+"="*((-len(qS))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iq(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,nR=ec(payload,alphabet_mode,
  hB,container_mode)
 if label_mode=="lower_encoded":
  rE=rE.lower()
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"encoded_data_chars":8*kD,
  "padding_chars":8*nR,"encoded_line_crlfs":8*len(eol)*nP,
  "footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=aT(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"base32",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,len(rE),len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("padding_count",nR),(
  "text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"base32_text":text,"base32_data":payload,"base32_encoded":
  rE}
_B16="0123456789ABCDEF";jM="0123456789abcdef"
def eb(payload,alphabet_mode,hB,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rE="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rE=" ".join(pairs)
 elif alphabet_mode=="colon":
  rE=":".join(pairs)
 elif alphabet_mode=="0x":
  rE="".join("0x"+p for p in pairs)
 else:
  rE="".join(pairs)
 raw=rE.encode()
 return raw,len(raw),0
def aS(rE,alphabet_mode):
 try:
  text=rE.decode("ascii")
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
 alphabet=jM if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def ip(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,nR=eb(payload,alphabet_mode,
  hB,container_mode)
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"encoded_data_chars":8*kD,
  "padding_chars":8*nR,"encoded_line_crlfs":8*len(eol)*nP,
  "footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=aS(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"base16",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,len(rE),len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("padding_count",nR),(
  "text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"base16_text":text,"base16_data":payload,"base16_encoded":
  rE}
def ej(payload,alphabet_mode):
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
def eh(payload,alphabet_mode,hB,container_mode):
 groups=ej(payload,alphabet_mode)
 if alphabet_mode=="space":
  rE=b" ".join(groups)
 else:
  rE=b"".join(groups)
 return rE,len(rE),0
def aY(rE,alphabet_mode):
 try:
  text=rE.decode("ascii")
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
   if ej(raw,"primary")[0].decode()!=group:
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
def iw(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  i8="<~";i1="~>"
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,nR=eh(payload,alphabet_mode,
  hB,container_mode)
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"encoded_data_chars":8*kD,
  "padding_chars":8*nR,"encoded_line_crlfs":8*len(eol)*nP,
  "footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=aY(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"base85",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,len(rE),len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("padding_count",nR),(
  "text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"base85_text":text,"base85_data":payload,"base85_encoded":
  rE}
oI=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
hX=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
hY=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cv(alphabet_mode):
 if alphabet_mode=="flickr":
  return hX
 if alphabet_mode=="ripple":
  return hY
 return oI
def ee(payload,alphabet_mode,hB,container_mode):
 alpha=cv(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jC="".join(reversed(digits));rE=alpha[0]*zeros+jC
 if alphabet_mode=="space":
  groups=[rE[i:i+8]for i in range(0,len(rE),8)];rE=" ".join(groups)
 raw=rE.encode()
 return raw,len(raw)-zeros,zeros
def aV(rE,alphabet_mode):
 try:
  text=rE.decode("ascii")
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
 alpha=cv(alphabet_mode)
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
def it(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,nR=ee(payload,alphabet_mode,
  hB,container_mode)
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"encoded_data_chars":8*kD,
  "padding_chars":8*nR,"encoded_line_crlfs":8*len(eol)*nP,
  "footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=aV(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"base58",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,len(rE),len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("padding_count",nR),(
  "text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"base58_text":text,"base58_data":payload,"base58_encoded":
  rE}
f9=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
jP=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
jO=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cw(alphabet_mode):
 if alphabet_mode=="upper":
  return jP
 if alphabet_mode=="lower":
  return jO
 return f9
def ef(payload,alphabet_mode,hB,container_mode):
 alpha=cw(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jC="".join(reversed(digits));rE=alpha[0]*zeros+jC
 if alphabet_mode=="space":
  groups=[rE[i:i+8]for i in range(0,len(rE),8)];rE=" ".join(groups)
 raw=rE.encode()
 return raw,len(raw)-zeros,zeros
def aW(rE,alphabet_mode):
 try:
  text=rE.decode("ascii")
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
 alpha=cw(alphabet_mode)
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
def iu(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,nR=ef(payload,alphabet_mode,
  hB,container_mode)
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"encoded_data_chars":8*kD,
  "padding_chars":8*nR,"encoded_line_crlfs":8*len(eol)*nP,
  "footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=aW(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"base62",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,len(rE),len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("padding_count",nR),(
  "text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"base62_text":text,"base62_data":payload,"base62_encoded":
  rE}
jN=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def ed(payload,alphabet_mode,hB,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jN[d]for d in digits);i+=2
 k0=len(chars);hL=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jN[d]for d in digits);hL=2
 rE="".join(chars)
 if alphabet_mode=="space":
  groups=[rE[j:j+8]for j in range(0,len(rE),8)];rE=" ".join(groups)
  if groups:
   k0+=len(groups)-1
 raw=rE.encode()
 return raw,k0,hL
def aU(rE,alphabet_mode):
 try:
  text=rE.decode("ascii")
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
 if any(c not in jN for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jN.index(c)for c in text];raw=bytearray()
 pH=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pH,3):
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
def ir(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,nR=ed(payload,alphabet_mode,
  hB,container_mode)
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"full_pair_chars":8*kD,
  "final_single_byte_chars":8*nR,"encoded_line_crlfs":8*len(eol)*
  nP,"footer":0 if qg else 8*len(i1),"footer_crlf":
  0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=aU(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"base45",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,rE.count(b" "),len(i0),len
  (i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("final_single_byte_chars",
  nR),("space_chars",rE.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"base45_text":text,"space_chars":rE.count(b" "),
  "base45_data":payload,"base45_encoded":rE}
jT=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def ii(payload,alphabet_mode,hB,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 nR=(-len(data))%4;padded=data+bytes(nR);chars=[]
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
  chars.extend(jT[d]for d in digits)
 rE="".join(chars)
 if alphabet_mode=="space":
  groups=[rE[j:j+8]for j in range(0,len(rE),8)];rE=" ".join(groups)
 raw=rE.encode()
 return raw,len(raw),nR
def bz(rE,alphabet_mode):
 try:
  text=rE.decode("ascii")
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
 if any(c not in jT for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[jT.index(c)for c in text];raw=bytearray()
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
def q7(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,nR=ii(payload,alphabet_mode,
  hB,container_mode)
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"encoded_chars":8*kD,
  "encoded_line_crlfs":8*len(eol)*nP,"footer":0 if qg else 8
  *len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=bz(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)<kM:
   ok=False
  if any(hC[kM:]):
   ok=False
  hC=hC[:kM]
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"z85",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,rE.count(b" "),len(i0),len
  (i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("zero_pad_bytes",nR),
  ("space_chars",rE.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"z85_text":text,"space_chars":rE.count(b" "),
  "z85_data":payload,"z85_encoded":rE}
e0=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def e3(mode):
 if mode=="rev_alpha":
  return e0[::-1]
 return e0
def bE(data,mode):
 alpha=e3(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def ek(payload,alphabet_mode,hB,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rE,stats=bE(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rE[j:j+8]for j in range(0,len(rE),8)];rE=" ".join(groups)
 raw=rE.encode()
 return raw,len(raw),stats
def aZ(rE,alphabet_mode):
 try:
  text=rE.decode("ascii")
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
 alpha=e3(alphabet_mode)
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
 back=bytes(raw);again,_stats=bE(back,alphabet_mode)
 if again!=text:
  return None
 return back
def ix(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats=ek(payload,alphabet_mode,
  hB,container_mode)
 (rm,rn,pair_count,final_n,final_b,nR)=stats
 if line_size:
  lines=[rE[i:i+line_size]for i in range(0,len(rE),line_size)]
 else:
  lines=[rE]if rE else[]
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=b"".join(line+eol for line in lines)
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"encoded_chars":8*kD,
  "encoded_line_crlfs":8*len(eol)*nP,"footer":0 if qg else 8
  *len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  if not eol:
   g9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nP:
    ok=False
   g9=b"".join(rows)
  if g9!=rE:
   ok=False
  hC=aZ(g9,alphabet_mode)
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"base91",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),len(rE),nR,byte_pad,
  len(text),kD,nP,rE.count(b" "),len(i0),len
  (i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",len(rE)),("final_flush_chars",
  nR),("space_chars",rE.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rm),("chunk14_count",rn),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,len(rE),nR,kD)
  ,"trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"base91_text":text,"space_chars":rE.count(b" "),
  "base91_data":payload,"base91_encoded":rE}
def ic(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=ic(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mq(data,i,cur,limit,mode):
 b=data[i];ln=ic(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def et(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mq(data,i,len(cur),limit,mode)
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
def j8(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return et(data,alphabet_mode,line_size,eol)
def dm(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nr):
   return None
  pk=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rr=row[:-1]
   else:
    rr=row
   if rr[-1:]in(b" ",b"\t"):
    return None
   pk.append(rr)
 else:
  pk=[];pos=0
  for j,ln in enumerate(nr):
   rr=body[pos:pos+ln]
   if len(rr)!=ln:
    return None
   pos+=ln
   if j<len(nr)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rr[-1:]in(b" ",b"\t"):
    return None
   pk.append(rr)
  if pos!=len(body):
   return None
 if[len(c)for c in pk]!=nr:
  return None
 text=b"".join(pk)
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
 back=bytes(out);again,_c,_s,_l=et(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sn(seq,line_size=76,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=j8(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"literal_chars":8*nt,"escaped_triplets"
  :24*m6,"literal_space_tab":8*je,"escaped_space_tab":24*
  iR,"soft_breaks":8*nR,"soft_break_crlfs":8*len(eol)*
  nR,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qg
  else 8*len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=dm(g9,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"qp",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("soft_breaks",nR),(
  "literal_space_tab",je),("text_bytes",len(text)),(
  "literal_count",nt),("escaped_count",m6),(
  "escaped_space_tab",iR),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"qp_text":text,"space_chars":je,"qp_data":payload,
  "qp_encoded":rE}
jR=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
oL=set(b"!$&'()*+,;=")
def gn(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jR:
  return True
 if mode=="subdelims"and byte in oL:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def j7(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gn(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dl(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=j7(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 nR=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],nR,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def ib(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dl(data,alphabet_mode,line_size,eol)
def cF(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nr):
   return None
  pk=rows
 else:
  pk=[];pos=0
  for ln in nr:
   rr=body[pos:pos+ln]
   if len(rr)!=ln:
    return None
   pos+=ln;pk.append(rr)
  if pos!=len(body):
   return None
 if[len(c)for c in pk]!=nr:
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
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
  elif gn(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dl(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qu(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=ib(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"literal_chars":8*nt,"percent_triplets"
  :24*m6,"line_crlfs":8*len(eol)*nR,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qg else 8*len(i1),
  "footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=cF(g9,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1)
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"pct",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "space_count",je),("text_bytes",len(text)),("literal_count",
  nt),("escaped_count",m6),("plus_count",iR),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"pct_text":text,"space_chars":je,"pct_data":
  payload,"pct_encoded":rE}
def gq(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gp(data,mode):
 offset=gq(mode)
 return"".join(chr(offset+byte)for byte in data)
def es(data,mode):
 mapped=gp(data,mode)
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
def cG(data,mode,line_size,eol):
 raw=es(data,mode);mapped=gp(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qi=len(mapped)-basic
 rP=raw.count(b"-");hc=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qi,rP,hc,nR,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def go(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cG(data,alphabet_mode,line_size,eol)
def b0(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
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
 offset=gq(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cG(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nX(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=go(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"punycode_body_chars":8*(kD-
  je),"delimiter_hyphens":8*je,"line_crlfs":8*len(eol)*
  nR,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qg
  else 8*len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=b0(g9,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"puny",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "delimiter_hyphens",je),("text_bytes",len(text)),(
  "basic_count",nt),("nonbasic_count",m6),(
  "first_hyphen_pos",iR),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"puny_text":text,"hyphen_chars":je,"puny_data":
  payload,"puny_encoded":rE}
def gC(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gB(data,mode):
 offset=gC(mode)
 return"".join(chr(offset+byte)for byte in data)
rc=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gy(ch,mode):
 if mode=="optional":
  return ch in rc
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gA(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rc:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rc and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def ey(data,mode):
 mapped=gB(data,mode)
 if mode=="optional":
  return gA(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kc(raw,mode):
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
def cN(data,mode,line_size,eol):
 raw=ey(data,mode);mapped=gB(data,mode)
 direct=sum(1 for ch in mapped if gy(ch,mode));sE=len(mapped)-direct
 starts,terms=kc(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sE,len(starts),starts[0]if starts else-1,nR,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cN(data,alphabet_mode,line_size,eol)
def b6(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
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
 offset=gC(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cN(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oq(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=gz(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"utf7_body_chars":8*(kD-je-
  l3),"shift_starts":8*je,"shift_terminators":8*
  l3,"line_crlfs":8*len(eol)*nR,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qg else 8*len(i1),
  "footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=b6(g9,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"utf7",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "shift_starts",je),("text_bytes",len(text)),("direct_count",
  nt),("shifted_count",m6),("first_shift_pos",iR),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",l3),("shift_start_positions",oc),(
  "shift_terminator_positions",qX))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"utf7_text":text,"shift_chars":je,"utf7_data":
  payload,"utf7_encoded":rE}
def gx(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gw(byte,mode):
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
def ex(data,mode):
 return"".join(gw(byte,mode)for byte in data).encode("ascii")
def kb(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nh=0;i=0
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
    nh+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 mz=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-mz-u_count-nh
 return(mz,u_count,esc,first,nh,tuple(dist),other)
def cM(data,mode,line_size,eol):
 raw=ex(data,mode)
 (mz,u_count,esc,first,nh,dist,other)=kb(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mz,u_count,esc,first,nR,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nh,
  dist,other)
 return body,encoded_chars,stats,lines
def gv(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cM(data,alphabet_mode,line_size,eol)
def b5(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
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
 back=bytes(out);again,_c,_s,_l=cM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oo(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=gv(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"backslash_chars":8*nt,"u_chars":8*
  m6,"hex_digit_chars":8*l3,"other_body_chars":8*qX,
  "line_crlfs":8*len(eol)*nR,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=b5(g9,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"uesc",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("backslash_count"
  ,nt),("u_count",m6),("first_escape_pos",iR),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",l3),("hex_digit_distribution",oc),(
  "other_body_chars",qX))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"uesc_text":text,"escape_chars":je,"uesc_data":
  payload,"uesc_encoded":rE}
def gh(byte,mode):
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
def ep(data,mode):
 return"".join(gh(byte,mode)for byte in data).encode("ascii")
def e9(mode):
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
def j0(raw,mode):
 dist=[0]*16;ent=0;first= -1;nh=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=e9(mode);i=0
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
     nh+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nh-semi
 return(amp,hash_count,ent,first,nh,tuple(dist),other,x_count,semi
  )
def cB(data,mode,line_size,eol):
 raw=ep(data,mode)
 (amp,hash_count,ent,first,nh,dist,other,x_count,semi)=j0(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,nR,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nh,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gg(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cB(data,alphabet_mode,line_size,eol)
def bX(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e9(mode)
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
 back=bytes(out);again,_c,_s,_l=cB(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ng(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=gg(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,x_count,
  lU)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"ampersand_chars":8*nt,"hash_chars":8*
  m6,"x_chars":8*x_count,"hex_digit_chars":8*l3,
  "semicolon_chars":8*lU,"other_body_chars":8*qX,
  "line_crlfs":8*len(eol)*nR,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=bX(g9,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"hent",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "entity_count",je),("text_bytes",len(text)),("ampersand_count"
  ,nt),("hash_count",m6),("first_entity_pos",iR),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",l3),("hex_digit_distribution",oc),(
  "other_body_chars",qX),("x_count",x_count),("semicolon_count",
  lU),("body_chars",kD))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"hent_text":text,"entity_chars":je,"hent_data":
  payload,"hent_encoded":rE}
def h6(byte,mode):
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
def e4(data,mode):
 return"".join(h6(byte,mode)for byte in data).encode("ascii")
def gf(mode):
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
def mm(raw,mode):
 dist=[0]*16;ent=0;first= -1;nh=0;mz=0;rU=0;space=0
 pat=gf(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mz+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));rU+=lead
   for c in digits:
    nh+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mz-nh-space
 return(mz,rU,ent,first,nh,tuple(dist),other,space,
  nh-rU)
def da(data,mode,line_size,eol):
 raw=e4(data,mode)
 (mz,rU,ent,first,nh,dist,other,space,qF)=mm(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mz,rU,ent,first,nR,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nh,
  dist,other,space,qF)
 return body,encoded_chars,stats,lines
def h5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return da(data,alphabet_mode,line_size,eol)
def cy(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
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
 back=bytes(out);again,_c,_s,_l=da(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def po(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=h5(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,x_count,
  lU)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"backslash_chars":8*nt,
  "leading_zero_hex_digit_chars":8*m6,"other_hex_digit_chars":8*
  lU,"space_chars":8*x_count,"other_body_chars":8*qX,
  "line_crlfs":8*len(eol)*nR,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=cy(g9,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"css",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("backslash_count"
  ,nt),("leading_zero_hex_digit_count",m6),(
  "first_escape_pos",iR),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",l3),(
  "hex_digit_distribution",oc),("other_body_chars",qX),(
  "space_count",x_count),("other_hex_digit_count",lU),(
  "body_chars",kD))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"css_text":text,"escape_chars":je,"css_data":
  payload,"css_encoded":rE}
def j4(byte,mode):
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
def gk(data,mode):
 return"".join(j4(byte,mode)for byte in data).encode("ascii")
def h9(mode):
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
def oY(raw,mode):
 dist=[0]*16;ent=0;first= -1;nh=0;mz=0;u_count=0;brace=0;m8=0
 pat=h9(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mz+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    m8+=1
   for c in digits:
    nh+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mz-u_count-brace-nh
 return(mz,u_count,ent,first,nh,tuple(dist),other,brace,
  m8)
def eq(data,mode,line_size,eol):
 raw=gk(data,mode)
 (mz,u_count,ent,first,nh,dist,other,brace,m8)=oY(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mz,u_count,ent,first,nR,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nh,
  dist,other,brace,m8)
 return body,encoded_chars,stats,lines
def j3(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eq(data,alphabet_mode,line_size,eol)
def dj(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=h9(mode)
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
 back=bytes(out);again,_c,_s,_l=eq(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rS(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=j3(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,x_count,
  lU)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"backslash_chars":8*nt,"u_chars":8*
  m6,"brace_chars":8*x_count,"hex_digit_chars":8*l3,
  "other_body_chars":8*qX,"line_crlfs":8*len(eol)*nR,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qg else 8*
  len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=dj(g9,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"js",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("backslash_count"
  ,nt),("u_count",m6),("first_escape_pos",iR),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",l3),("hex_digit_distribution",oc),(
  "other_body_chars",qX),("brace_count",x_count),(
  "first_hex_digit_one_count",lU),("body_chars",kD))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"js_text":text,"escape_chars":je,"js_data":payload
  ,"js_encoded":rE}
def fh(byte,mode):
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
def dt(data,mode):
 return"".join(fh(byte,mode)for byte in data).encode("ascii")
def ev(mode):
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
def ie(raw,mode):
 dist=[0]*16;ent=0;first= -1;nh=0;mz=0;x_count=0;brace=0;m8=0
 pat=ev(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mz+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    m8+=1
   for c in digits:
    nh+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mz-x_count-brace-nh
 return(mz,x_count,ent,first,nh,tuple(dist),other,brace,
  m8)
def b2(data,mode,line_size,eol):
 raw=dt(data,mode)
 (mz,x_count,ent,first,nh,dist,other,brace,m8)=ie(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mz,x_count,ent,first,nR,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nh,
  dist,other,brace,m8)
 return body,encoded_chars,stats,lines
def fg(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b2(data,alphabet_mode,line_size,eol)
def bO(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ev(mode)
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
 back=bytes(out);again,_c,_s,_l=b2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lR(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=fg(payload,alphabet_mode,
  line_size,eol)
 (nt,m6,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,x_count,
  lU)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"backslash_chars":8*nt,"x_chars":8*
  m6,"brace_chars":8*x_count,"hex_digit_chars":8*l3,
  "other_body_chars":8*qX,"line_crlfs":8*len(eol)*nR,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qg else 8*
  len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=bO(g9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"regex",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("backslash_count"
  ,nt),("x_count",m6),("first_escape_pos",iR),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",l3),("hex_digit_distribution",oc),(
  "other_body_chars",qX),("brace_count",x_count),(
  "first_hex_digit_one_count",lU),("body_chars",kD))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"regex_text":text,"escape_chars":je,"regex_data":
  payload,"regex_encoded":rE}
d7={}
def ra(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def f8(packed_bytes,n,coder="lzma2",nN="identifiers",bcj
 =False,iT=False,files=1,folders=None,fD=None,
 hd=None):
 if folders is None:
  folders=1;fD=[packed_bytes];hd=[n]
 pack=(1+ra(0)+ra(folders)+1+sum(ra(x)for x in
  fD)+1+1+4*folders+1)
 if coder=="lzma1":
  gX=1+3+ra(5)+5
 elif coder=="copy":
  gX=1+1
 else:
  gX=1+1+ra(1)+1
 if bcj:
  gX+=1+4
 unpack=(1+1+ra(folders)+1+folders*(ra(2 if bcj else 1)+
  gX)+1+sum(ra(x)for x in hd)+(ra(n)if bcj
  else 0)+1+1+4*folders+1)
 if nN=="none":
  name_prop=0;name_bytes=0
 elif nN=="x":
  name_bytes=4;name_prop=1+ra(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+ra(1+24*files)+1+24*files
 kT=(1+ra(files)+name_prop+(32 if iT else 0)+1)
 total=1+1+pack+unpack+1+kT+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":kT,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jz(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jG=False,qC=4,coder="lzma2",
 container_mode="primary",nN="identifiers",solid=None,bcj=False,
 iT=False):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 wlit=max(1,mF(v))if v else 0
 mX=chunk_size if coder=="lzma2"else max(1,n)
 kt=[seq[i:i+mX]for i in range(0,n,mX)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;c4=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;dK=0;hA=0
 packed_bits=0;kC=0;decoded=[];ok=True;fD=[]
 for ci,chunk in enumerate(kt):
  base=ci*mX;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;i6=0;counts["uncompressed_chunk"]+=1
   kC+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kC))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hA+=pad;packed_bits+=payload+pad
   fD.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,i6,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=j6(chunk,i,window,max_len,overlap,jG)
   g7=ell<min_match
   if lazy and not g7 and i+1<m:
    pz,_dn=j6(chunk,i+1,window,max_len,overlap,jG)
    if pz>=ell+1:
     g7=True
   if g7:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qC>0 else[];tokens=[];l4=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pT=mF(ell)
    if qC>0 and arg in ring:
     slot=ring.index(arg);charge=4+pT;tkind="rep_match"
    else:
     slot= -1;charge=20+pT;tkind="explicit_match"
    if qC>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qC:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   l4+=charge
  if coder=="lzma1":
   choice="lzma";i6=0;payload=l4+32;pad=(-payload)%8;sB=0
   reset="lzma1"
  else:
   hs=l4+32;p6=(-hs)%8;eY=m*wlit
   l7=(-eY)%8
   if 48+hs+p6<=24+eY+l7:
    choice="lzma"
   else:
    choice="uncompressed"
   sB=(24+eY+l7-(48+hs+p6))
   if choice=="lzma":
    i6=48;payload=hs;pad=p6;reset="dict+state+props"
   else:
    i6=24;payload=eY;pad=l7;reset="uncompressed"
    sB= -sB
  chunk_headers+=i6;hA+=pad;packed_bits+=i6+payload+pad
  fD.append((i6+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   i6,payload,pad,sB))
  if choice=="lzma":
   c4+=l4;dK+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    kC+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kC))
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
   uncomp_bits+=payload;kC+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kC))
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
 if solid=="nonsolid"and len(kt)>1:
  end_control=8*len(kt)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=f8(packed_bytes,n,coder=coder,nN=nN,bcj=
   bcj,iT=iT,files=files,folders=len(kt)or 1,
   fD=fD or[0],hd=[len(c)for c in
   kt]or[0])
 else:
  meta=f8(packed_bytes,n,coder=coder,nN=nN,bcj=
   bcj,iT=iT,files=files)
 signature=256;fN=8*meta["bytes"]
 if container_mode=="encoded_header":
  rM=meta["bytes"];fG=24+8*rM+8
  enc=f8(fG//8,rM);m0=1+enc["pack"]+enc["unpack"]+1
  fN=8*m0+fG
  meta=dict(meta,bytes=m0,encoded_header_packed=fG)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fN=0
 elif container_mode=="no_container":
  signature=0;fN=0
 f1=c4+uncomp_bits
 split={"signature":signature,"metadata":fN,"chunk_headers":
  chunk_headers,"tokens":f1,"end_marker":dK,
  "padding":hA,"end_control":end_control}
 total=sum(split.values());payload=f1+dK;header=total-payload
 fixed=total-f1
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kt),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
d7={}
def fj(byte,mode):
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
def du(data,mode):
 return"".join(fj(byte,mode)for byte in data).encode("ascii")
def ew(mode):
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
def ig(raw,mode):
 dist=[0]*16;ent=0;first= -1;nh=0;dollar=0;quote=0;mz=0;u_count=0
 zero=0;one=0;pat=ew(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mz+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nh+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mz-u_count-zero-one-nh
 return(dollar,quote,mz,u_count,zero,one,ent,first,nh,tuple
  (dist),other)
def b3(data,mode,line_size,eol):
 raw=du(data,mode)
 (dollar,quote,mz,u_count,zero,one,ent,first,nh,dist,other)\
  =ig(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mz,u_count,zero,one,ent,first,nR,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nh,dist,other)
 return body,encoded_chars,stats,lines
def fi(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b3(data,alphabet_mode,line_size,eol)
def bP(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ew(mode)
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
 back=bytes(out);again,_c,_s,_l=b3(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lW(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=fi(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nt,u_count,zero_count,one_count,
  je,iR,nR,jY,max_line_len,mean_line_len
  ,l3,oc,qX)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nt,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  l3,"other_body_chars":8*qX,"line_crlfs":8*len(eol)*
  nR,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qg
  else 8*len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=bP(g9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"shell",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nt)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",iR),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",l3),(
  "hex_digit_distribution",oc),("other_body_chars",qX),(
  "body_chars",kD))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"shell_text":text,"escape_chars":je,"shell_data":
  payload,"shell_encoded":rE}
gb=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fe(byte,mode):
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
def dk(data,mode):
 return"".join(fe(byte,mode)for byte in data).encode("ascii")
def er(mode):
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
def ia(raw,mode):
 lL=mode in gb;dist=[0]*(8 if lL else 16);ent=0;first= -1
 dollar=0;quote=0;mz=0;u_count=0;x_count=0;jj=0;nh=0
 pat=er(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mz+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lL:
    jj+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nh+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mz-u_count-x_count-jj-nh
 return(dollar,quote,mz,u_count,x_count,jj,ent,first,
  nh,tuple(dist),other)
def bZ(data,mode,line_size,eol):
 raw=dk(data,mode)
 (dollar,quote,mz,u_count,x_count,jj,ent,first,nh,
  dist,other)=ia(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fe(byte,mode).encode("ascii")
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
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mz,u_count,x_count,jj,ent,first,
  nR,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nh,dist,other)
 return body,encoded_chars,stats,lines
def fd(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bZ(data,alphabet_mode,line_size,eol)
def bJ(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=er(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gb:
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
 back=bytes(out);again,_c,_s,_l=bZ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lK(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=fd(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nt,u_count,x_count,octal_digit_count,
  je,iR,nR,jY,max_line_len,mean_line_len
  ,l3,oc,qX)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nt,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  l3,"other_body_chars":8*qX,"line_crlfs":8*len(eol)*
  nR,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qg
  else 8*len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=bJ(g9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"octal",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nt)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iR),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  l3),("digit_distribution",oc),("other_body_chars",
  qX),("body_chars",kD))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"octal_text":text,"escape_chars":je,"octal_data":
  payload,"octal_encoded":rE}
cu=("octalesc",)
def h8(byte,mode):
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
def fa(data,mode):
 return"".join(h8(byte,mode)for byte in data).encode("ascii")
def gi(mode):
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
def mo(raw,mode):
 lL=mode in cu;dist=[0]*(8 if lL else 16);ent=0
 first= -1;dollar=0;quote=0;mz=0;u_count=0;x_count=0;jj=0;nh=0
 pat=gi(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mz+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lL:
    jj+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nh+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mz-u_count-x_count-jj-nh
 return(dollar,quote,mz,u_count,x_count,jj,ent,first,
  nh,tuple(dist),other)
def de(data,mode,line_size,eol):
 raw=fa(data,mode)
 (dollar,quote,mz,u_count,x_count,jj,ent,first,nh,
  dist,other)=mo(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=h8(byte,mode).encode("ascii")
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
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mz,u_count,x_count,jj,ent,first,
  nR,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nh,dist,other)
 return body,encoded_chars,stats,lines
def h7(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return de(data,alphabet_mode,line_size,eol)
def cC(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gi(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cu:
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
 back=bytes(out);again,_c,_s,_l=de(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pK(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=h7(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nt,u_count,x_count,octal_digit_count,
  je,iR,nR,jY,max_line_len,mean_line_len
  ,l3,oc,qX)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nt,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  l3,"other_body_chars":8*qX,"line_crlfs":8*len(eol)*
  nR,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qg
  else 8*len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=cC(g9,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"hex",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nt)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iR),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  l3),("digit_distribution",oc),("other_body_chars",
  qX),("body_chars",kD))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"hex_text":text,"escape_chars":je,"hex_data":
  payload,"hex_encoded":rE}
e1=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bq=("octalesc",)
def en(byte,mode):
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
def cx(data,mode):
 return"".join(en(byte,mode)for byte in data).encode("ascii")
def c8(mode):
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
def el(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gd(raw,mode):
 iB=mode in e1;lL=mode in bq
 if iB:
  dist=[0]*2
 elif lL:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;mz=0;zero_count=0;x_count=0
 jj=0;nh=0;gQ=0;pat=c8(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=el(m,mode);b_count+=token.count(98)
   mz+=token.count(92);x_count+=token.count(120)
   if iB:
    gQ+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lL:
    jj+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nh+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-mz-zero_count-x_count-jj\
  -nh
 return(b_count,one_count,mz,zero_count,x_count,jj,ent,
  first,nh,tuple(dist),other,gQ)
def bF(data,mode,line_size,eol):
 raw=cx(data,mode)
 (b_count,one_count,mz,zero_count,x_count,jj,ent,first,
  nh,dist,other,gQ)=gd(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=en(byte,mode).encode("ascii")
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
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,mz,zero_count,x_count,jj,ent,
  first,nR,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nh,dist,other,gQ)
 return body,encoded_chars,stats,lines
def em(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bF(data,alphabet_mode,line_size,eol)
def br(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=c8(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=el(m,mode)
   if mode in e1:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bq:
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
 back=bytes(out);again,_c,_s,_l=bF(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iA(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=em(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nt,zero_count,x_count,octal_digit_count,
  je,iR,nR,jY,max_line_len,mean_line_len
  ,l3,oc,qX,binary_digit_count)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nt,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*l3,"other_body_chars":8*qX,
  "line_crlfs":8*len(eol)*nR,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qg else 8*len(i1),"footer_crlf":0 if
  qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=br(g9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"binary",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nt),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",iR),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",l3),(
  "digit_distribution",oc),("other_body_chars",qX),(
  "body_chars",kD),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"binary_text":text,"escape_chars":je,"binary_data"
  :payload,"binary_encoded":rE}
dZ=("primary","boundary","check","minimal","chrprint")
ba=("primary","boundary","check","minimal","chrprint",
 "dent")
a3=("binesc",);bb=("octalesc",)
def dd(byte,mode):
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
 return"".join(dd(byte,mode)for byte in data).encode("ascii"
  )
def cz(mode):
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
def db(m,mode):
 return m.group(1)
def e5(raw,mode):
 g3=mode in ba;iB=mode in a3
 lL=mode in bb
 if g3:
  dist=[0]*10
 elif iB:
  dist=[0]*2
 elif lL:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;mz=0;binary_digit_count=0
 x_count=0;jj=0;nh=0;pat=cz(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=db(m,mode);d_count+=token.count(100)
   mz+=token.count(92);x_count+=token.count(120)
   if g3:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iB:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif lL:
    jj+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nh+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-mz-binary_digit_count-x_count\
  -jj-nh
 total_digit_count=decimal_digit_count+binary_digit_count+jj+nh
 return(d_count,decimal_digit_count,mz,binary_digit_count,x_count,
  jj,ent,first,nh,tuple(dist),other,total_digit_count)
def bs(data,mode,line_size,eol):
 raw=bV(data,mode)
 (d_count,decimal_digit_count,mz,binary_digit_count,x_count,
  jj,ent,first,nh,dist,other,total_digit_count)=e5(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dd(byte,mode).encode("ascii")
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
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,mz,binary_digit_count,x_count,
  jj,ent,first,nR,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nh,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dc(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bs(data,alphabet_mode,line_size,eol)
def bk(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cz(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=db(m,mode)
   if mode in dZ:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a3:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bb:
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
def g2(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=dc(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nt,binary_digit_count,x_count,
  octal_digit_count,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,
  total_digit_count)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nt,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*l3,"other_body_chars":8*
  qX,"line_crlfs":8*len(eol)*nR,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qg else 8*len(i1),
  "footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=bk(g9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"decimal",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nt),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iR),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",l3),("digit_distribution",
  oc),("other_body_chars",qX),("body_chars",kD),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"decimal_text":text,"escape_chars":je,
  "decimal_data":payload,"decimal_encoded":rE}
ea=("primary","boundary","check","minimal","chrprint")
bh=("primary","boundary","check","minimal","chrprint")
aR=("descesc","dent");a8=("binesc",)
bj=("octalesc",)
def dv(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cK(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dx(byte,mode):
 if mode=="minimal":
  return"\\t"+cK(byte)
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
  return"\\t"+dv(byte)
 return"\\t"+dv(byte)
def b4(data,mode):
 return"".join(dx(byte,mode)for byte in data).encode("ascii"
  )
def cL(mode):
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
def bQ(m,mode):
 return m.group(1)
def fm(raw,mode):
 hR=mode in bh
 g3=mode in aR
 iB=mode in a8;lL=mode in bj
 if hR:
  dist=[0]*3
 elif g3:
  dist=[0]*10
 elif iB:
  dist=[0]*2
 elif lL:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;mz=0;decimal_digit_count=0
 x_count=0;jj=0;nh=0;pat=cL(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bQ(m,mode)
   t_count+=token.count(116);mz+=token.count(92);x_count+=token.count(120)
   if hR:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif g3:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iB:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lL:
    jj+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nh+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-mz-decimal_digit_count\
  -x_count-jj-nh
 total_digit_count=ternary_digit_count+decimal_digit_count+jj+nh
 return(t_count,ternary_digit_count,mz,decimal_digit_count,x_count
  ,jj,ent,first,nh,tuple(dist),other,total_digit_count)
def by(data,mode,line_size,eol):
 raw=b4(data,mode)
 (t_count,ternary_digit_count,mz,decimal_digit_count,x_count,
  jj,ent,first,nh,dist,other,total_digit_count)=fm(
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
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,mz,decimal_digit_count,x_count
  ,jj,ent,first,nR,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nh,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dw(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return by(data,alphabet_mode,line_size,eol)
def bo(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cL(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bQ(m,mode)
   if mode in ea:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a8:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bj:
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
 back=bytes(out);again,_c,_s,_l=by(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hQ(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=dw(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nt,decimal_digit_count,x_count,
  octal_digit_count,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,
  total_digit_count)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nt,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*l3,"other_body_chars":8*
  qX,"line_crlfs":8*len(eol)*nR,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qg else 8*len(i1),
  "footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=bo(g9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"ternary",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nt),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iR),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",l3),("digit_distribution",
  oc),("other_body_chars",qX),("body_chars",kD),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"ternary_text":text,"escape_chars":je,
  "ternary_data":payload,"ternary_encoded":rE}
bU=("primary","boundary","check","minimal","chrprint")
aG=("primary","boundary","check","minimal",
 "chrprint")
ar=("ternesc",);aq=("descesc","dent")
aB=("binesc",);aH=("octalesc",)
def bK(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bv(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def al(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bM(byte,mode):
 if mode=="minimal":
  return"\\q"+bv(byte)
 if mode=="ternesc":
  return"\\t"+al(byte)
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
  return"\\q"+bK(byte)
 return"\\q"+bK(byte)
def bm(data,mode):
 return"".join(bM(byte,mode)for byte in data).encode(
  "ascii")
def bw(mode):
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
def a9(m,mode):
 return m.group(1)
def cH(raw,mode):
 dT=mode in aG
 hR=mode in ar
 g3=mode in aq
 iB=mode in aB
 lL=mode in aH
 if dT:
  dist=[0]*4
 elif hR:
  dist=[0]*3
 elif g3:
  dist=[0]*10
 elif iB:
  dist=[0]*2
 elif lL:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;mz=0;ternary_digit_count=0
 x_count=0;jj=0;nh=0;pat=bw(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a9(m,mode)
   q_count+=token.count(113);mz+=token.count(92);x_count+=token.count(120)
   if dT:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hR:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif g3:
    for c in digits:
     dist[c-48]+=1
   elif iB:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lL:
    jj+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nh+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-mz-ternary_digit_count\
  -x_count-jj-nh
 total_digit_count=quaternary_digit_count+ternary_digit_count+jj\
  +nh
 return(q_count,quaternary_digit_count,mz,ternary_digit_count,
  x_count,jj,ent,first,nh,tuple(dist),other,
  total_digit_count)
def a2(data,mode,line_size,eol):
 raw=bm(data,mode)
 (q_count,quaternary_digit_count,mz,ternary_digit_count,x_count,
  jj,ent,first,nh,dist,other,total_digit_count)=cH(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bM(byte,mode).encode("ascii")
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
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,mz,ternary_digit_count,
  x_count,jj,ent,first,nR,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nh,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a2(data,alphabet_mode,line_size,eol)
def aK(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bw(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a9(m,mode)
   if mode in bU:
    value=int(digits,4)
   elif mode in ar:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aB:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aH:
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
 back=bytes(out);again,_c,_s,_l=a2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dS(seq,line_size=64,alphabet_mode="primary",hB
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=bL(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nt,ternary_digit_count,x_count,
  octal_digit_count,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,
  total_digit_count)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nt,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*l3,
  "other_body_chars":8*qX,"line_crlfs":8*len(eol)*nR,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qg else 8*
  len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=aK(g9,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"quaternary",data_mode,n,8*len(i7),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nt),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iR),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",l3),("digit_distribution",
  oc),("other_body_chars",qX),("body_chars",kD),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"quaternary_text":text,"escape_chars":je,
  "quaternary_data":payload,"quaternary_encoded":rE}
d8=("primary","boundary","check","minimal","chrprint")
bf=("primary","boundary","check","minimal","chrprint")
at=("quatesc",);aQ=("ternesc",)
aP=("descesc","dent");a7=("binesc",)
bg=("octalesc",)
def dn(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cI(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def am(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aL(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dp(byte,mode):
 if mode=="minimal":
  return"\\5"+cI(byte)
 if mode=="quatesc":
  return"\\q"+am(byte)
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
  return"\\5"+dn(byte)
 return"\\5"+dn(byte)
def b1(data,mode):
 return"".join(dp(byte,mode)for byte in data).encode("ascii"
  )
def cJ(mode):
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
def bN(m,mode):
 return m.group(1)
def ff(raw,mode):
 hG=mode in bf
 dT=mode in at
 hR=mode in aQ
 g3=mode in aP
 iB=mode in a7;lL=mode in bg
 if hG:
  dist=[0]*5
 elif dT:
  dist=[0]*4
 elif hR:
  dist=[0]*3
 elif g3:
  dist=[0]*10
 elif iB:
  dist=[0]*2
 elif lL:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;mz=0
 quaternary_digit_count=0;x_count=0;jj=0;nh=0
 pat=cJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bN(m,mode)
   if hG:
    five_count+=token.count(53)
   mz+=token.count(92);x_count+=token.count(120)
   if hG:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif dT:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hR:
    for c in digits:
     dist[c-48]+=1
   elif g3:
    for c in digits:
     dist[c-48]+=1
   elif iB:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lL:
    jj+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nh+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-mz-quaternary_digit_count\
  -x_count-jj-nh
 total_digit_count=senary_digit_count+quaternary_digit_count+jj+nh
 return(five_count,senary_digit_count,mz,quaternary_digit_count,
  x_count,jj,ent,first,nh,tuple(dist),other,
  total_digit_count)
def bx(data,mode,line_size,eol):
 raw=b1(data,mode)
 (five_count,senary_digit_count,mz,quaternary_digit_count,x_count,
  jj,ent,first,nh,dist,other,total_digit_count)=ff(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dp(byte,mode).encode("ascii")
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
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,mz,quaternary_digit_count,
  x_count,jj,ent,first,nR,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nh,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def do(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bx(data,alphabet_mode,line_size,eol)
def bn(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cJ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bN(m,mode)
   if mode in d8:
    value=int(digits,5)
   elif mode in at:
    value=int(digits,4)
   elif mode in aQ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a7:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bg:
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
 back=bytes(out);again,_c,_s,_l=bx(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hF(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=do(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nt,quaternary_digit_count,x_count,
  octal_digit_count,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,
  total_digit_count)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nt,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*l3,
  "other_body_chars":8*qX,"line_crlfs":8*len(eol)*nR,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qg else 8*
  len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=bn(g9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"quinary",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nt),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iR),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  l3),("digit_distribution",oc),("other_body_chars",
  qX),("body_chars",kD),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"quinary_text":text,"escape_chars":je,
  "quinary_data":payload,"quinary_encoded":rE}
d6=("primary","boundary","check","minimal","chrprint")
bc=("primary","boundary","check","minimal","chrprint")
ae=("enneaesc",);ao=("octaesc",)
af=("heptaesc",);an=("hexaesc",)
ag=("pentaesc",);ah=("tetraesc",)
aA=("triesc",);ay=("duoesc",)
aF=("unesc",);a5=("nonesc",)
aE=("octesc",);az=("septesc",)
a6=("senesc",);aN=("quinesc",)
ap=("quatesc",);aO=("ternesc",)
aM=("descesc","dent");a4=("binesc",)
be=("octalesc",)
def dg(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def cD(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def aj(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def ab(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def ad(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def ax(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def au(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def aD(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def a0(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aC(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def aw(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def a1(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aI(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ak(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aJ(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def di(byte,mode):
 if mode=="minimal":
  return"\\i"+cD(byte)
 if mode=="enneaesc":
  return"\\n"+aa(byte)
 if mode=="octaesc":
  return"\\o"+aj(byte)
 if mode=="heptaesc":
  return"\\e"+ab(byte)
 if mode=="hexaesc":
  return"\\h"+ai(byte)
 if mode=="pentaesc":
  return"\\p"+ac(byte)
 if mode=="tetraesc":
  return"\\q"+ad(byte)
 if mode=="triesc":
  return"\\t"+ax(byte)
 if mode=="duoesc":
  return"\\d"+au(byte)
 if mode=="unesc":
  return"\\u"+aD(byte)
 if mode=="nonesc":
  return"\\9"+a0(byte)
 if mode=="octesc":
  return"\\8"+aC(byte)
 if mode=="septesc":
  return"\\7"+aw(byte)
 if mode=="senesc":
  return"\\6"+a1(byte)
 if mode=="quinesc":
  return"\\5"+aI(byte)
 if mode=="quatesc":
  return"\\q"+ak(byte)
 if mode=="ternesc":
  return"\\t"+aJ(byte)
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
  return"\\i"+dg(byte)
 return"\\i"+dg(byte)
def bY(data,mode):
 return"".join(di(byte,mode)for byte in data).encode("ascii"
  )
def cE(mode):
 if mode=="minimal":
  return re.compile(rb"\\i(0|[1-9ABCDEFGHIJ][0-9ABCDEFGHIJ]{0,1})")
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
 return re.compile(rb"\\i([0-9ABCDEFGHIJ]{2})")
def bI(m,mode):
 return m.group(1)
def fb(raw,mode):
 hj=mode in bc
 cP=mode in ae
 dP=mode in ao
 cR=mode in af
 dM=mode in an
 cW=mode in ag
 cZ=mode in ah
 eV=mode in aA
 eH=mode in ay
 f4=mode in aF
 ji=mode in a5
 fP=mode in aE
 eS=mode in az
 jw=mode in a6
 hG=mode in aN
 dT=mode in ap
 hR=mode in aO
 g3=mode in aM
 iB=mode in a4;lL=mode in be
 if hj:
  dist=[0]*20
 elif cP:
  dist=[0]*19
 elif dP:
  dist=[0]*18
 elif cR:
  dist=[0]*17
 elif dM:
  dist=[0]*16
 elif cW:
  dist=[0]*15
 elif cZ:
  dist=[0]*14
 elif eV:
  dist=[0]*13
 elif eH:
  dist=[0]*12
 elif f4:
  dist=[0]*11
 elif ji:
  dist=[0]*9
 elif fP:
  dist=[0]*8
 elif eS:
  dist=[0]*7
 elif jw:
  dist=[0]*6
 elif hG:
  dist=[0]*5
 elif dT:
  dist=[0]*4
 elif hR:
  dist=[0]*3
 elif g3:
  dist=[0]*10
 elif iB:
  dist=[0]*2
 elif lL:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;i_count=0;icosary_digit_count=0;mz=0
 enneadecary_digit_count=0;x_count=0;jj=0;nh=0
 pat=cE(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bI(m,mode)
   if hj:
    i_count+=token.count(105)
   mz+=token.count(92);x_count+=token.count(120)
   if hj:
    icosary_digit_count+=len(digits)
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cP:
    enneadecary_digit_count+=len(digits)
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dP:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif cR:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dM:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cW:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif cZ:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif eV:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eH:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif f4:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif ji:
    for c in digits:
     dist[c-48]+=1
   elif fP:
    for c in digits:
     dist[c-48]+=1
   elif eS:
    for c in digits:
     dist[c-48]+=1
   elif jw:
    for c in digits:
     dist[c-48]+=1
   elif hG:
    for c in digits:
     dist[c-48]+=1
   elif dT:
    for c in digits:
     dist[c-48]+=1
   elif hR:
    for c in digits:
     dist[c-48]+=1
   elif g3:
    for c in digits:
     dist[c-48]+=1
   elif iB:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lL:
    jj+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nh+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-i_count-icosary_digit_count-mz-enneadecary_digit_count\
  -x_count-jj-nh
 total_digit_count=icosary_digit_count+enneadecary_digit_count+jj\
  +nh
 return(i_count,icosary_digit_count,mz,enneadecary_digit_count,
  x_count,jj,ent,first,nh,tuple(dist),other,
  total_digit_count)
def bt(data,mode,line_size,eol):
 raw=bY(data,mode)
 (i_count,icosary_digit_count,mz,enneadecary_digit_count,x_count,
  jj,ent,first,nh,dist,other,total_digit_count)=fb(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=di(byte,mode).encode("ascii")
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
 nR=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(i_count,icosary_digit_count,mz,enneadecary_digit_count,
  x_count,jj,ent,first,nR,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nh,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dh(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bt(data,alphabet_mode,line_size,eol)
def bl(body,mode,line_size,eol,nr):
 if not body:
  return b""if not nr else None
 pk=[];pos=0
 for idx,ln in enumerate(nr):
  rr=body[pos:pos+ln]
  if len(rr)!=ln:
   return None
  pos+=ln;pk.append(rr)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pk:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pk)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cE(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bI(m,mode)
   if mode in d6:
    value=int(digits,20)
   elif mode in ae:
    value=int(digits,19)
   elif mode in ao:
    value=int(digits,18)
   elif mode in af:
    value=int(digits,17)
   elif mode in an:
    value=int(digits,16)
   elif mode in ag:
    value=int(digits,15)
   elif mode in ah:
    value=int(digits,14)
   elif mode in aA:
    value=int(digits,13)
   elif mode in ay:
    value=int(digits,12)
   elif mode in aF:
    value=int(digits,11)
   elif mode in a5:
    value=int(digits,9)
   elif mode in aE:
    value=int(digits,8)
   elif mode in az:
    value=int(digits,7)
   elif mode in a6:
    value=int(digits,6)
   elif mode in aN:
    value=int(digits,5)
   elif mode in ap:
    value=int(digits,4)
   elif mode in aO:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a4:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in be:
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
def hh(seq,line_size=64,alphabet_mode="primary",hB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gs(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mF(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  og=(data_bits+7)//8;data_bytes=dict_bytes+og
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(og*8-data_bits)).to_bytes(og,"big")if og else b""
  else:
   sym=bytes(og)
  payload=dictionary+sym;byte_pad=og*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i8=(f"-----begin {member_name}-----")
  i1=(f"-----end {member_name}-----")
 else:
  i8=(f"-----BEGIN {member_name}-----")
  i1=(f"-----END {member_name}-----")
 i7=i8.encode()+eol;i0=i1.encode()+eol
 rE,kD,stats,lines=dh(payload,alphabet_mode,
  line_size,eol)
 (i_count,icosary_digit_count,nt,enneadecary_digit_count,x_count,
  octal_digit_count,je,iR,nR,jY,
  max_line_len,mean_line_len,l3,oc,qX,
  total_digit_count)=stats
 nP=len(lines)
 qg=container_mode in("no_header_footer","header_footer_excluded")
 kY=b""if qg else i7
 kZ=b""if qg else i0;body=rE+(eol if lines else b"")
 text=kY+body+kZ
 split={"header":0 if qg else 8*len(i8),"header_crlf":0 if
  qg else 8*len(eol),"i_chars":8*i_count,"icosary_digit_chars":8*
  icosary_digit_count,"backslash_chars":8*nt,
  "enneadecary_digit_chars":8*enneadecary_digit_count,"x_chars":8*x_count
  ,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*l3
  ,"other_body_chars":8*qX,"line_crlfs":8*len(eol)*nR,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qg else 8*
  len(i1),"footer_crlf":0 if qg else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hD=data_bits;i6=total-hD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qg:
   if not raw.startswith(i7):
    ok=False
   raw=raw[len(i7):]
   if not raw.endswith(i0):
    ok=False
   raw=raw[:len(raw)-len(i0)]if i0 else raw
  g9=raw
  if g9!=body:
   ok=False
  hC=bl(g9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hC is None:
   ok=False;hC=b""
  kM=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hC)!=kM:
   ok=False
  if alphabet_mode=="check":
   if len(hC)<4:
    ok=False;hC=b""
   else:
    body,chk=(hC[:-4],hC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hC=body
  if hC!=payload:
   ok=False
  if len(hC)!=data_bytes:
   ok=False
  fork=hC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eU=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eU-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kC=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kC+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kC))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i6/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i6\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nU=((0,n,"icosary",data_mode,n,8*len(i7),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i8,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nP,len(i7),kD,nR,byte_pad,len
  (text),kD,nP,je,len(i0),len(
  i0),len(text),line_size,data_mode,len(i7),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i8.encode()),tuple(i1.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i7)),("data_bytes",data_bytes),("lines",
  nP),("encoded_chars",kD),("line_breaks",nR),(
  "escape_count",je),("text_bytes",len(text)),("i_count",i_count
  ),("icosary_digit_count",icosary_digit_count),("backslase_count",
  nt),("enneadecary_digit_count",enneadecary_digit_count),(
  "x_count",x_count),("octal_digit_count",octal_digit_count),(
  "first_escape_pos",iR),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",l3),(
  "digit_distribution",oc),("other_body_chars",qX),(
  "body_chars",kD),("total_digit_count",total_digit_count))
 return{"total":total,"header":i6,"preamble":i6,
  "payload":hD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nU,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nR,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i6,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nR,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nR,"archive_pad_bytes":nR,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nP,kD,nR,kD),
  "trailer_hex":(tuple(i0),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i7),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i7),"main_block":len
  (i7),"file_block":len(i7),"archive_block_bytes":len(
  i7)+len(i0),"dir_offset":len(i7),
  "dir_length":nP,"offsets":(len(i7),),"header_bytes":
  i7,"icosary_text":text,"escape_chars":je,
  "icosary_data":payload,"icosary_encoded":rE}
def dO(ids):
 key=tuple(ids)
 if key in d7:
  return d7[key]
 result=av(list(ids));d7[key]=result
 return result
def av(ids):
 freq=i2(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=cX(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=hh(ids)
 cd=float(hh(ids,alphabet_mode="enneaesc")[
  "total"])
 cV=float(hh(ids,alphabet_mode="octaesc")["total"
  ])
 cm=float(hh(ids,alphabet_mode="heptaesc")[
  "total"])
 cS=float(hh(ids,alphabet_mode="hexaesc")["total"
  ])
 co=float(hh(ids,alphabet_mode="pentaesc")[
  "total"])
 cr=float(hh(ids,alphabet_mode="tetraesc")[
  "total"])
 dV=float(hh(ids,alphabet_mode="triesc")["total"])
 dG=float(hh(ids,alphabet_mode="duoesc")["total"])
 eZ=float(hh(ids,alphabet_mode="unesc")["total"])
 hx=float(hh(ids,alphabet_mode="nonesc")["total"])
 eM=float(hh(ids,alphabet_mode="octesc")["total"])
 dU=float(hh(ids,alphabet_mode="septesc")["total"]
  )
 hI=float(hh(ids,alphabet_mode="senesc")["total"])
 fS=float(hF(ids)["total"])
 cY=float(dS(ids)["total"])
 f0=float(hQ(ids)["total"])
 fr=float(g2(ids)["total"])
 gR=float(iA(ids)["total"])
 ni=float(pK(ids)["total"]);jk=float(lK(ids)["total"])
 jB=float(lW(ids)["total"])
 jo=float(lR(ids)["total"]);pP=float(rS(ids)["total"])
 mP=float(po(ids)["total"]);k7=float(ng(ids)["total"])
 l6=float(oo(ids)["total"]);ma=float(oq(ids)["total"])
 lP=float(nX(ids)["total"]);nT=float(qu(ids)["total"])
 qy=float(sn(ids)["total"]);gO=float(ix(ids)["total"])
 ox=float(q7(ids)["total"])
 gJ=float(ir(ids)["total"])
 gL=float(iu(ids)["total"])
 gK=float(it(ids)["total"])
 gN=float(iw(ids)["total"])
 gH=float(ip(ids)["total"])
 gI=float(iq(ids)["total"])
 gM=float(iv(ids)["total"])
 me=float(ow(ids)["total"]);ov=float(q5(ids)["total"])
 os=float(q2(ids)["total"]);nk=float(pM(ids)["total"])
 nj=float(pL(ids)["total"]);ne=float(pI(ids)["total"])
 ot=float(q3(ids)["total"]);nS=float(qt(ids)["total"])
 oC=float(q9(ids)["total"]);mv=float(o6(ids)["total"])
 nq=float(pV(ids)["total"]);mw=float(o7(ids)["total"])
 mE=float(pe(ids)["total"]);n1=float(qz(ids)["total"])
 o5=float(rj(ids)["total"]);kB=float(mO(ids)["total"])
 oj=float(qW(ids)["total"])
 hJ=float(jz(ids)["total"])
 oA=float(q8(ids)["total"]);mf=float(oB(ids)["total"])
 k1=float(nf(ids)["total"]);q6=float(sV(ids)["total"])
 iG=float(kl(ids)["total"]);nG=float(p9(ids)["total"])
 ez=float(fn(ids,0.5)[0])if n else 0.0
 jg=float(lu(ids)["total"])
 lv=float(nE(ids)["total"]);lr=float(nB(ids)["total"])
 nA=float(p5(ids)["total"]);lt=float(nC(ids)["total"])
 nD=float(p7(ids)["total"])
 hM=float(jE(ids)["total"])
 nz=float(p2(ids)["total"]);mg=float(oD(ids)["total"])
 gT=float(iF(ids)["total"])
 ft=float(g4(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rC=kG(ids)
 pm_c=si(ids);gol=i4(ids);rans_c=n0(ids);tans_c=oi(ids)
 np,_,_=hg(freq)
 k8=float(sum(f*np[x]for x,f in freq.items()))
 fX=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 rT=n*h_bits;_,p4=rX(ids);bwt=pd(ids);ppm=qw(ids)
 ctw=pp(ids);rep=eQ(ids);dmc=pw(ids)
 lw=float(nF(ids)["total"])
 hz=[("icosary",b_lz),("enneadecary",cd),(
  "octodecary",cV),("heptadecary",cm),(
  "hexadecary",cS),("pentadecary",co),(
  "tetradecary",cr),("tridecary",dV),(
  "duodecary",dG),("undecary",eZ),("nonary",
  hx),("octonary",eM),("septenary",dU)
  ,("senary",hI),("quinary",fS),("quaternary",
  cY),("ternary",f0),("decimal",fr),(
  "binary",gR),("hex",ni),("octal",jk),("shell"
  ,jB),("regex",jo),("js",pP),("css",mP),(
  "hent",k7),("uesc",l6),("utf7",ma),("puny",
  lP),("pct",nT),("qp",qy),("base91",gO),(
  "z85",ox),("base45",gJ),("base62",gL),(
  "base58",gK),("base85",gN),("base16",gH),
  ("base32",gI),("base64",gM),("yenc",me),(
  "xxe",ov),("uue",os),("hqx",nk),("hog",nj),
  ("grp",ne),("wad",ot),("pak",nS),("zoo",oC)
  ,("arc",mv),("lha",nq),("arj",mw),("cab",mE
  ),("rar",n1),("ar",o5),("cpio",kB),("tar",
  oj),("7z",hJ),("zip",oA),("zlib",mf),(
  "gzip",k1),("xz",q6),("bzip2",iG),("lzx",
  nG),("lznt1",jg),("lzrw",lv),("lzjb",lr
  ),("lzf",nA),("lzma",lt),("lzo",nD),("snappy",
  hM),("lz4",nz),("zstd",mg),("brotli",
  gT),("deflate",ft),("lzss",lw),("lzw",
  float(p8(ids)["total"])),("lz77",lw),("adaptive_huffman",
  float(fo(ids))),("elias_delta",float(rC["totals"][
  "delta"])),("elias_gamma",float(rC["totals"]["gamma"])),(
  "elias_omega",float(rC["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",k8),
  ("shannon_length",fX),("fixed_length",float(n*mF(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",rT),(
  "arithmetic_terminated",rT+2 if n else 0.0),("adaptive_arithmetic"
  ,ez),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",p4)]
 iJ=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hz)
 elems=core["elements"];counts=core["counts"];nw=counts.get("literal",0)
 rep_n=0;kN=0;sI=nw;hr=core["archive_blocks"]
 eX=core["extra_n"];ro=core["chunks"]
 def oe(vals):
  return(r12(r6(vals)),r12(nL(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sj(vals)))
 def mT(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def ku(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];pX=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 rV=sorted(pX,key=lambda r:(-r[1],repr(r[0])))[:10]
 lj=sorted(pX,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mF(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 lY=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "i_chars",split["i_chars"]),("icosary_digit_chars",split[
  "icosary_digit_chars"]),("backslash_chars",split["backslash_chars"]),(
  "enneadecary_digit_chars",split["enneadecary_digit_chars"]),("x_chars",
  split["x_chars"]),("octal_digit_chars",split["octal_digit_chars"]),(
  "hex_digit_chars",split["hex_digit_chars"]),("other_body_chars",split[
  "other_body_chars"]),("line_crlfs",split["line_crlfs"]),("final_crlf",
  split["final_crlf"]),("footer",split["footer"]),("footer_crlf",split[
  "footer_crlf"]),))
 sB=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];iH=[e[6]for e in elems]
 fR=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-rT),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),sI,nw,rep_n,kN,ro,
  hr,eX,n,r12(ratio(sI,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kN,sI)),oe(ml_vals),oe(of_vals)
  ,oe(iH),mT(ml_vals),mT(of_vals),mT
  (core["rep_slots"]),mT([e[2]for e in elems]),lY,(core[
  "wlit"],core["chunk_size"],core["window"]),(ro,hr,
  eX),(sI,ro,n),tuple(rV),tuple(lj),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sB,ku((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),ku((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",ro,ro),("header_block",hr,ro),(
  "extra_block",eX,ro),("token",sI,sI),(
  "literal",nw,sI),("rep_match",rep_n,sI),(
  "explicit_match",kN,sI),("match",rep_n+kN,sI)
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
 jH=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jm,prev=[],None
 for k in ks:
  pc=hh(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   ry=(0.0,)*6
  else:
   ry=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jm.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+ry);prev=vals
 fH=(fR,iJ,jH,tuple(jm))
 primary=per_token
 def jI(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=hh(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def km(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 hS=[jI("line_76",line_size=76),jI("line_72",
  line_size=72),jI("no_wrapping",line_size=0),jI(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jI
  ("minimal_icosary",alphabet_mode="minimal"),jI(
  "enneadecary_escape",alphabet_mode="enneaesc"),jI(
  "octodecary_escape",alphabet_mode="octaesc"),jI(
  "heptadecary_escape",alphabet_mode="heptaesc"),jI(
  "hexadecary_escape",alphabet_mode="hexaesc"),jI(
  "pentadecary_escape",alphabet_mode="pentaesc"),jI(
  "tetradecary_escape",alphabet_mode="tetraesc"),jI(
  "tridecary_escape",alphabet_mode="triesc"),jI(
  "duodecary_escape",alphabet_mode="duoesc"),jI(
  "undecary_escape",alphabet_mode="unesc"),jI("nonary_escape",
  alphabet_mode="nonesc"),jI("octonary_escape",alphabet_mode=
  "octesc"),jI("septenary_escape",alphabet_mode="septesc"),
  jI("senary_escape",alphabet_mode="senesc"),jI(
  "quinary_escape",alphabet_mode="quinesc"),jI(
  "quaternary_escape",alphabet_mode="quatesc"),jI(
  "ternary_escape",alphabet_mode="ternesc"),jI("decimal_escape",
  alphabet_mode="descesc"),jI("decimal_entity",alphabet_mode=
  "dent"),jI("binary_escape",alphabet_mode="binesc"),jI
  ("hex_escape",alphabet_mode="hexesc"),jI("octal_escape",
  alphabet_mode="octalesc"),jI("shell_escape",alphabet_mode=
  "shellesc"),jI("regex_escape",alphabet_mode="regexesc"),
  jI("js_escape",alphabet_mode="jsesc"),jI("css_escape"
  ,alphabet_mode="cssesc"),jI("html_entity",alphabet_mode="hent"
  ),jI("chr_printable",alphabet_mode="chrprint"),jI(
  "checksum_double_sha256",alphabet_mode="check"),jI("lf",
  line_mode="lf"),jI("longer_label",label_mode="longer"),
  jI("no_header_footer",container_mode="no_header_footer"),
  jI("header_footer_excluded",container_mode=
  "header_footer_excluded"),jI("crlfs_excluded",container_mode=
  "crlfs_excluded"),jI("container_excluded",container_mode=
  "data_only"),jI("data_8bit",data_mode="byte8"),jI(
  "data_utf8_newline",data_mode="utf8"),jI("data_dictionary",
  data_mode="dictionary"),jI("reversed",list(reversed(ids))),
  jI("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jI("hapax_removed",[x for x in ids if x not in hapax]),
  jI("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  hS.append(jI(f"cap_{cap_k}_overflow",km(
   cap_k)))
 half=n//2
 se=[jI("first_half",ids[:half]),jI("second_half",
  ids[half:]),jI("even_positions",ids[1::2]),jI(
  "odd_positions",ids[0::2])]
 if hapax:
  mW=gs(hapax)[0];px=[x for x in ids if x!=mW]
 else:
  px=list(ids)
 rA=[]
 for x in ids:
  rA.append(x)
  if x in hapax:
   rA.append(x)
 jx=[jI("drop_one_hapax_type",px),jI(
  "duplicate_hapax",rA)]
 variants=(tuple(hS),tuple(se),tuple(jx))
 sgt=sD(freq)if n else{"h":0.0,"p0":0.0}
 qP=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=lT(freq)[0];katz_h=hk(freq)[0];jm_h=kJ(jm_qs(freqs))
 kn_h,mkn_h,_=le(freq);wb_h,ou,_=mc(freq)
 rG,qH,sd_b=dB(ids);huff_l=ratio(k8,n)
 n9=ratio(fX,n);rJ=float(mF(v))if v>1 else 0.0
 ij=(fn(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(p4,n)
 lz_c=len(lq(ids)["phrases"]);rZ=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sk=ratio(sum(ppm["escape_counts"].values()),n)
 rG=[("icosary",ratio(b_lz,n)*ln2),("enneadecary",ratio(
  cd,n)*ln2),("octodecary",ratio(cV,n)*ln2),
  ("heptadecary",ratio(cm,n)*ln2),("hexadecary",ratio(
  cS,n)*ln2),("pentadecary",ratio(co,n)*ln2)
  ,("tetradecary",ratio(cr,n)*ln2),("tridecary",ratio(
  dV,n)*ln2),("duodecary",ratio(dG,n)*ln2),(
  "undecary",ratio(eZ,n)*ln2),("nonary",ratio(hx,n)
  *ln2),("octonary",ratio(eM,n)*ln2),("septenary",ratio(
  dU,n)*ln2),("senary",ratio(hI,n)*ln2),("quinary"
  ,ratio(fS,n)*ln2),("quaternary",ratio(cY,n)*
  ln2),("ternary",ratio(f0,n)*ln2),("decimal",ratio(
  fr,n)*ln2),("binary",ratio(gR,n)*ln2),("hex",ratio
  (ni,n)*ln2),("octal",ratio(jk,n)*ln2),("shell",ratio(
  jB,n)*ln2),("regex",ratio(jo,n)*ln2),("js",ratio(
  pP,n)*ln2),("css",ratio(mP,n)*ln2),("hent",ratio(
  k7,n)*ln2),("uesc",ratio(l6,n)*ln2),("utf7",ratio(
  ma,n)*ln2),("puny",ratio(lP,n)*ln2),("pct",ratio(
  nT,n)*ln2),("qp",ratio(qy,n)*ln2),("base91",ratio(
  gO,n)*ln2),("z85",ratio(ox,n)*ln2),("base45",ratio(
  gJ,n)*ln2),("base62",ratio(gL,n)*ln2),("base58",
  ratio(gK,n)*ln2),("base85",ratio(gN,n)*ln2),(
  "base16",ratio(gH,n)*ln2),("base32",ratio(gI,n)*ln2
  ),("base64",ratio(gM,n)*ln2),("yenc",ratio(me,n)*ln2)
  ,("xxe",ratio(ov,n)*ln2),("uue",ratio(os,n)*ln2),("hqx",
  ratio(nk,n)*ln2),("hog",ratio(nj,n)*ln2),("grp",ratio(
  ne,n)*ln2),("wad",ratio(ot,n)*ln2),("pak",ratio(nS
  ,n)*ln2),("zoo",ratio(oC,n)*ln2),("arc",ratio(mv,n)*ln2),
  ("lha",ratio(nq,n)*ln2),("arj",ratio(mw,n)*ln2),("cab",
  ratio(mE,n)*ln2),("rar",ratio(n1,n)*ln2),("ar",ratio(
  o5,n)*ln2),("cpio",ratio(kB,n)*ln2),("tar",ratio(
  oj,n)*ln2),("7z",ratio(hJ,n)*ln2),("zip",ratio(
  oA,n)*ln2),("zlib",ratio(mf,n)*ln2),("gzip",ratio(
  k1,n)*ln2),("xz",ratio(q6,n)*ln2),("bzip2",ratio(
  iG,n)*ln2),("lzx",ratio(nG,n)*ln2),("lznt1",ratio(
  jg,n)*ln2),("lzrw",ratio(lv,n)*ln2),("lzjb",ratio(
  lr,n)*ln2),("lzf",ratio(nA,n)*ln2),("lzma",ratio(
  lt,n)*ln2),("lzo",ratio(nD,n)*ln2),("snappy",ratio(
  hM,n)*ln2),("lz4",ratio(nz,n)*ln2),("zstd",ratio(
  mg,n)*ln2),("brotli",ratio(gT,n)*ln2),("deflate",
  ratio(ft,n)*ln2),("lzss",ratio(lw,n)*ln2),("lzw",
  ratio(p8(ids)["total"],n)*ln2),("lz77",ratio(lw,n)*ln2),(
  "adaptive_huffman",ratio(fo(ids),n)*ln2),("elias_delta",
  ratio(rC["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rC[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rC["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sk),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",rZ),(
  "huffman",huff_l*ln2),("shannon_length",n9*ln2),("fixed_length",
  rJ*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(rT+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  ij*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qP),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  ou),("perks",g5(freqs,ratio(1,v))[0]),("laplace",
  g5(freqs,1.0)[0]),("jeffreys",g5(freqs,0.5)[0]),(
  "wolpert_wolf",g5(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sc(freqs)["primary"])]+rG
 lQ={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sC=sd_b/ln2;entropy_comp=[]
 for label,val in rG:
  val_b=val if label in lQ else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sC)),r12(ratio(val_b-per_token,sC))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qH]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pq=mQ=rv=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pq+=ratio(count,v)
  mQ+=ratio(k*count,n)
  nc=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rv+=nc
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  p3=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=p3
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pq),r12(mQ),r12(nc),r12(rv),r12(p3),r12
   (cum_lz),r12(r6([occ_lengths[i]for i in idx])),r12(r6([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rv+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(r6([occ_lengths[i
  ]for i in gt_idx])),r12(r6([first_pos[x]for x in gt]))))
 mN=(h_bits,per_token)
 g6=gs(x for x,f in freq.items()if f>=3);per_id=[]
 sp,so={},{}
 for ident in g6:
  f=freq[ident];p=ratio(f,n);n7= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sf=list(ids);sf.remove(ident)
  q0=[x for x in ids if x!=ident]
  def leave(seq):
   qN=i2(seq)
   hb=(cX(qN)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(hh(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mN):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,ql=leave(sf);typ,qZ=leave(q0)
  sp[ident]=qZ[1]-mN[1];so[ident]=ql[1]-mN[1]
  kf=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(n7),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kf),r12(ratio(kf,b_lz)))+occ+typ)
 if g6:
  mA=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rk=[gs(x for x in g6 if test(sp[x]))for
   test in mA]
  mZ=sorted(g6,key=lambda x:(-freq[x],repr(x)))
  py=sorted(g6,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sp[x]),r12(so[x])
    )
  eligible=(len(g6),stats4([sp[x]for x in g6]),
   stats4([so[x]for x in g6]),[(len(bd),bd)for bd in
   rk],[entry(x)for x in mZ[:10]],[entry(x)for x in py[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nL(vals)),r12(sj(vals))]
  bands={"above_mean":gs(x for x,f in freq.items()if f*v>n),
   "at_mean":gs(x for x,f in freq.items()if f*v==n),
   "below_mean":gs(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"icosary":fH,"primary":r12(primary),
  "variants":variants,"entropy_comp":entropy_comp,"richness_comp":
  richness_comp,"shares":shares,"spectrum":spectrum,"eligible":eligible,
  "summary":summary,"bands":bands}
def l5(ids):
 freq=i2(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def mU():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def iN():
 out=[]
 for text in mU():
  out+=re.findall(r"analyze_results identifier-icosary-escape",text,flags
   =re.IGNORECASE)
 return out
def dF():
 return sum(len(re.findall(r"identifier-icosary-escape",t,flags=re.
  IGNORECASE))for t in mU())
def test_analyze_results_identifier_icosary_escape_total():
 ids=cn();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_icosary_escape_maximum():
 ids=cn()
 assert max(i2(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gG(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_icosary_escape_minimum():
 ids=cn()
 assert min(i2(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gG(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_icosary_escape_plugin():
 sm=dO(cn())
 assert sm["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_icosary_escape_primary():
 sm=dO(cn())
 assert sm["icosary"]==EXPECTED_ICOSARY
 assert sm["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_ICOSARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","i_chars",
  "icosary_digit_chars","backslash_chars","enneadecary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==20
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_ICOSARY[1])==99
 assert EXPECTED_ICOSARY[1][0][0]=="icosary"
 assert EXPECTED_ICOSARY[1][1][0]=="enneadecary"
 assert EXPECTED_ICOSARY[1][2][0]=="octodecary"
 assert EXPECTED_ICOSARY[1][3][0]=="heptadecary"
 assert EXPECTED_ICOSARY[1][4][0]=="hexadecary"
 assert EXPECTED_ICOSARY[1][5][0]=="pentadecary"
 assert EXPECTED_ICOSARY[1][6][0]=="tetradecary"
 assert EXPECTED_ICOSARY[1][7][0]=="tridecary"
 assert EXPECTED_ICOSARY[1][8][0]=="duodecary"
 assert EXPECTED_ICOSARY[1][9][0]=="undecary"
 assert EXPECTED_ICOSARY[1][10][0]=="nonary"
 assert EXPECTED_ICOSARY[1][11][0]=="octonary"
 assert EXPECTED_ICOSARY[1][12][0]=="septenary"
 assert EXPECTED_ICOSARY[1][13][0]=="senary"
 assert EXPECTED_ICOSARY[1][14][0]=="quinary"
 assert EXPECTED_ICOSARY[1][15][0]=="quaternary"
 assert EXPECTED_ICOSARY[1][16][0]=="ternary"
 assert EXPECTED_ICOSARY[1][17][0]=="decimal"
 assert EXPECTED_ICOSARY[1][18][0]=="binary";assert EXPECTED_ICOSARY[1][19][0]=="hex"
 assert EXPECTED_ICOSARY[1][20][0]=="octal"
 assert EXPECTED_ICOSARY[1][21][0]=="shell"
 assert EXPECTED_ICOSARY[1][22][0]=="regex";assert EXPECTED_ICOSARY[1][23][0]=="js"
 assert EXPECTED_ICOSARY[1][24][0]=="css";assert EXPECTED_ICOSARY[1][25][0]=="hent"
 assert EXPECTED_ICOSARY[1][26][0]=="uesc";assert EXPECTED_ICOSARY[1][27][0]=="utf7"
 assert EXPECTED_ICOSARY[1][28][0]=="puny";assert EXPECTED_ICOSARY[1][29][0]=="pct"
 assert EXPECTED_ICOSARY[1][30][0]=="qp";assert EXPECTED_ICOSARY[1][31][0]=="base91"
 assert EXPECTED_ICOSARY[1][32][0]=="z85";assert EXPECTED_ICOSARY[1][33][0]=="base45"
 assert EXPECTED_ICOSARY[1][34][0]=="base62"
 assert EXPECTED_ICOSARY[1][35][0]=="base58"
 assert EXPECTED_ICOSARY[1][36][0]=="base85"
 assert EXPECTED_ICOSARY[1][37][0]=="base16"
 assert EXPECTED_ICOSARY[1][38][0]=="base32"
 assert EXPECTED_ICOSARY[1][39][0]=="base64"
 assert EXPECTED_ICOSARY[1][40][0]=="yenc";assert EXPECTED_ICOSARY[1][41][0]=="xxe"
 assert EXPECTED_ICOSARY[1][42][0]=="uue";assert EXPECTED_ICOSARY[1][43][0]=="hqx"
 assert EXPECTED_ICOSARY[1][44][0]=="hog";assert EXPECTED_ICOSARY[1][45][0]=="grp"
 assert EXPECTED_ICOSARY[1][46][0]=="wad";assert EXPECTED_ICOSARY[1][47][0]=="pak"
 assert EXPECTED_ICOSARY[1][48][0]=="zoo";assert EXPECTED_ICOSARY[1][49][0]=="arc"
 assert EXPECTED_ICOSARY[1][50][0]=="lha";assert EXPECTED_ICOSARY[1][51][0]=="arj"
 assert EXPECTED_ICOSARY[1][52][0]=="cab";assert EXPECTED_ICOSARY[1][53][0]=="rar"
 assert EXPECTED_ICOSARY[1][54][0]=="ar";assert EXPECTED_ICOSARY[1][55][0]=="cpio"
 assert EXPECTED_ICOSARY[1][56][0]=="tar";assert EXPECTED_ICOSARY[1][57][0]=="7z"
 assert EXPECTED_ICOSARY[1][58][0]=="zip";assert EXPECTED_ICOSARY[1][59][0]=="zlib"
 assert EXPECTED_ICOSARY[1][60][0]=="gzip";assert prim[42][22][7][0]=="i_count"
 assert prim[42][22][8][0]=="icosary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="enneadecary_digit_count"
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
 assert EXPECTED_ICOSARY[1][61][0]=="xz"
 for row in EXPECTED_ICOSARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_ICOSARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_icosary_escape_prefix():
 rows=EXPECTED_ICOSARY[3];prim=EXPECTED_ICOSARY[0];assert rows[-1][0]==EXPECTED_TOTAL
 assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_icosary_escape_variants():
 sm=dO(cn())
 assert sm["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==49
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_icosary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icosary_escape_comp():
 sm=dO(cn())
 assert sm["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==132
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["icosary","enneadecary"
  ,"octodecary","heptadecary","hexadecary","pentadecary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sm["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sm["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_icosary_escape_spectrum():
 sm=dO(cn())
 assert sm["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_icosary_escape_eligible():
 sm=dO(cn())
 assert sm["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_icosary_escape_elig_ids():
 o9=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);o9+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(o9)==EXPECTED_ELIGIBLE[0]
 assert len(set(o9))==len(o9);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(o9);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icosary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pb=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pb==sorted(pb)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_icosary_escape_summary():
 sm=dO(cn())
 assert sm["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_icosary_escape_bands():
 sm=dO(cn());assert sm["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_icosary_escape_top_shares():
 ids=cn();assert l5(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_icosary_escape_top10():
 freq=i2(cn())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_icosary_escape_bottom10():
 freq=i2(cn())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_icosary_escape_dist():
 freq=i2(cn())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_icosary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rz(1)+gamma)<1e-9
 assert abs(qY(1)-math.pi**2/6)<1e-9;assert eJ(5)=="00101"
 assert eF(5)=="01101";assert eN(4)=="101000"
 assert bH(1)==[0];assert bH(2)==[1]
 assert bH(3)==[0,0];assert bH(4)==[1,0]
 assert dy(0)==8
 assert dh(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,0,0,
  -1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert dh(b"\x00","primary",64,b"\r\n")[0]==b"\\i00"
 assert dh(b"Hello","primary",64,b"\r\n")[0]==b"\\i3C\\i51\\i58"b"\\i58\\i5B"
 assert dh(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert dh(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]==b"\\i0\\i1\\iA\\iCF"
 assert dh(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bl(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n",[8])\
  ==b"\x00\xff"
 assert bl(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert dh(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bl(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",[8])\
  ==b"\x00\xff"
 assert bl(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert dh(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bl(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n",[8])\
  ==b"\x00\xff"
 assert bl(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert dh(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bl(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",[8])\
  ==b"\x00\xff"
 assert bl(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert dh(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bl(b"\\p000\\p120\r\n","pentaesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert bl(b"\\p121\r\n","pentaesc",64,b"\r\n",[5])is None
 assert dh(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bl(b"\\q000\\q143\r\n","tetraesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert bl(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert dh(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bl(b"\\t000\\t168\r\n","triesc",64,b"\r\n",[10]
  )==b"\x00\xff"
 assert bl(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert dh(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert dh(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert dh(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert dh(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert dh(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert dh(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert dh(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\i4C\\i00"
 assert bl(b"\\i00\r\n","primary",64,b"\r\n",[4])==b"\x00"
 assert bl(b"\\i3C\\i51\r\n","primary",64,b"\r\n",[8])\
  ==b"He"
 assert bl(b"\\iCF\r\n","primary",64,b"\r\n",[4])==b"\xff"
 assert bl(b"\\i0a\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0b\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0c\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0d\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0e\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0f\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0g\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0h\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0i\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0j\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\iCG\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\iJJ\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\i0K\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert bl(b"i00\r\n","primary",64,b"\r\n",[3])is None
 assert bl(b"\\i0\r\n","primary",64,b"\r\n",[3])is None
 assert bl(b"\\i0\\i1\\iA\\iCF\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bl(b"\\i00\r\n","minimal",64,b"\r\n",[4])is None
 assert bl(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",[10]
  )==b"\x00\xff"
 assert bl(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert bl(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[10])\
  ==b"\x00\xff"
 assert bl(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert bl(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",[10]
  )==b"\x00\xff"
 assert bl(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert bl(b"\\8000\\8377\r\n","octesc",64,b"\r\n",[10]
  )==b"\x00\xff"
 assert bl(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert bl(b"\\7000\\7513\r\n","septesc",64,b"\r\n",[10
  ])==b"\x00\xff"
 assert bl(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert bl(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert bl(b"\\t100111\r\n","ternesc",64,b"\r\n",[8])is None
 assert dh(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bl(b"\\50000\\52010\r\n","quinesc",64,b"\r\n",[
  12])==b"\x00\xff"
 assert dh(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bl(b"\\q0000\\q3333\r\n","quatesc",64,b"\r\n",[
  12])==b"\x00\xff"
 assert bl(b"Hi&<>$'\\i4C\\i00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bl(b"\\i00 \r\n","primary",64,b"\r\n",[5])is None
 assert bl(b"\\i00\t\r\n","primary",64,b"\r\n",[5])is None
 assert bl(b"\xff\\i00\r\n","primary",64,b"\r\n",[5])is None
 mG=dh(b"foob","check",64,b"\r\n")
 qA=bl(mG[0]+b"\r\n","check",64,b"\r\n",[
  len(r)for r in mG[3]])
 assert qA[:4]==b"foob";assert len(qA)==8
 single=hh(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icosary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icosary_text"].endswith(b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("i_count",single["data_bytes"])
 assert single["fields"][8]==("icosary_digit_count",2*single["data_bytes"
  ])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("enneadecary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=hh(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"];core=hh(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 pZ=hh([f"x{i}"for i in range(70)]);assert pZ["chunks"]==1
 assert pZ["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"enneaesc"},{"alphabet_mode":"octaesc"},{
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
  assert hh(seq,**kw)["decode_ok"]is True,kw
 assert hF(seq)["decode_ok"]is True
 assert dS(seq)["decode_ok"]is True
 assert hQ(seq)["decode_ok"]is True
 assert lW(seq)["decode_ok"]is True
 assert lR(seq)["decode_ok"]is True;assert rS(seq)["decode_ok"]is True
 assert po(seq)["decode_ok"]is True;assert ng(seq)["decode_ok"]is True
 assert nX(seq)["decode_ok"]is True;assert qu(seq)["decode_ok"]is True
 assert ix(seq)["decode_ok"]is True;assert q7(seq)["decode_ok"]is True
 assert ir(seq)["decode_ok"]is True
 assert ir(seq)["decode_ok"]is True
 assert iu(seq)["decode_ok"]is True;assert q3(seq)["decode_ok"]is True
 assert qt(seq)["decode_ok"]is True;assert o6(seq)["decode_ok"]is True
 assert o7(seq)["decode_ok"]is True;assert pe(seq)["decode_ok"]is True
 assert qz(seq)["decode_ok"]is True;assert rj(seq)["decode_ok"]is True
 assert mO(seq)["decode_ok"]is True
 assert jz(seq)["decode_ok"]is True;assert q8(seq)["decode_ok"]is True
 assert oB(seq)["decode_ok"]is True;assert nf(seq)["decode_ok"]is True
 assert sV(seq)["decode_ok"]is True;assert kl(seq)["decode_ok"]is True
 assert p9(seq)["decode_ok"]is True;assert lu(seq)["decode_ok"]is True
 assert nB(seq)["decode_ok"]is True;assert p5(seq)["decode_ok"]is True
 assert nC(seq)["decode_ok"]is True;assert p7(seq)["decode_ok"]is True
 assert jE(seq)["decode_ok"]is True;assert p2(seq)["decode_ok"]is True
 assert oD(seq)["decode_ok"]is True
 assert iF(seq)["decode_ok"]is True
 assert g4(seq)["decode_ok"]is True
 assert nF(seq)["decode_ok"]is True;assert ri(seq)["decode_ok"]is True
 assert fo(seq)==ri(seq)["total"];empty=dO([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["icosary"][3]==()
 qD=dO(["a"]*20);assert qD["eligible"][0]==1
 assert qD["plugin"][0]==0.0;assert qD["primary"]>0.0
 nM=["a","b","a","c","a","b"];mixed=dO(nM)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert si(seq)["decode_ok"]is True
 assert i4(seq)["decode_ok"]is True
 assert oi(seq)["decode_ok"]is True;assert n0(seq)["decode_ok"]is True
 assert kG(seq)["decode_ok"]is True;assert p8(seq)["decode_ok"]is True
def test_analyze_results_identifier_icosary_escape_first_last():
 ids=cn();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert iN()==EXPECTED_DOC_ANCHORS
 assert dF()==EXPECTED_DOC_OCCURRENCES
