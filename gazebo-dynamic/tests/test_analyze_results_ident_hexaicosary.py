"""Static parity contract (#9314): scripts/analyze_results.py identifier-hexaicosary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_hexaicosary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_hexaicosary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HEXAICOSARY,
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
def cR():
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
def jq(ids):
 return Counter(ids)
def g5(ids,target):
 return sorted(x for x,f in jq(ids).items()if f==target)
def n9(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sx(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sJ(vals):
 if not vals:
  return 0.0
 mu=sx(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sx(vals)),r12(n9(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dx(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rX(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def ro(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sC(freqs,n=None,v=None,js=None,nV=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nV is None:
  nV=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nV):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rX(big_a+1)-sum(((f+a)/big_a)*rX(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sr=rows[0]if rows else None
 for r in rows:
  if sr is None or r["w"]>sr["w"]:
   sr=r
 return{"rows":rows,"primary":primary,"map":sr,"n":n,"v":v}
im=0.5772156649015328606
def dl(k):
 p8=sum(1/j for j in range(1,k));psi_k= -im+p8
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 qd=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*qd
def dq(freq):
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
def d6(ids):
 freq=jq(ids);n,v=len(ids),len(freq)
 k6=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jQ=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in k6],[(label,0.0)for label in
   jQ],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dx(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sG=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dl(f))for f in freq.
  values())
 pL=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pL*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qp=0.0
  for ident,f in freq.items():
   sR=dict(freq);sR[ident]-=1;qp+=(f/n)*dx(sR)
  nM=n*h-(n-1)*qp
 else:
  nM=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 r6=[("miller_madow",h+corr),("panzeri_treves",sG),(
  "grassberger",grassberger),("hausser_strimmer",dq(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nM)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sY=sum(1 for f in freq.values()if f>10)
 rU=sum(1 for f in freq.values()if 2<=f<=10)
 kO=(sY+rU/theta if theta>0 else float(v))
 if pL>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pL*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pL+v1/pL*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 ju=(v/pL if pL>0 else float(v))
 q6=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",kO),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  ju),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return r6,q6,sd_b
def hx(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rX(big_a+1)-sum(((f+beta)/big_a)*rX(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gw(freqs,sS):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sS>=1:
  return 0.0
 return-sum((1-sS)*(f/n)*math.log((1-sS)*(f/n))for f in freqs)
def ti(freqs,sS,split):
 base=gw(freqs,sS)
 if sS>0 and split>0:
  return base+sS*math.log(split/sS)
 return base
def mF(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sS=v1/(n+v1)if n+v1>0 else 0.0
 return(gw(freqs,sS),ti(freqs,sS,v1),sS)
def k7(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def ja(ps,qs):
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
def kn_qs(freqs,pS=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pS*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pS,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gd(freq):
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
 _,_,_,_,c1,c2,c3=gd(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lJ(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return k7(qs),k7(qms),lam
def hK(freq):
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
def lI(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(k7(jm_qs(freqs)),hK(freq))
def qf(freq,oK=5,pS=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>oK for f in freqs];rV=n if n_q is None else n_q
 qs=[(f-pS)/rV if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sS=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  s4=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sS/s4 if s4 else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":k7(qs),"alpha":alpha,"r":sS,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hJ(freq):
 raw=qf(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,oK=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>oK for f in freqs];rV=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rV if s and rV else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":k7(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mk(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def fj(freq,kmax=10,rv=False,use_z=True,j1=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qK=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qK):
  q=qK[idx-1]if idx else 0;t=(qK[idx+1]if idx+1<len(qK)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qK if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if j1 is not None:
  b=j1;a=sx([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rv else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sx(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oz(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def s1(freq,kmax=10,rv=False,use_z=True,j1=None,
 sS=None,pS="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=fj(freq,kmax=kmax,rv=
  rv,use_z=use_z,j1=j1)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sS is None else sS
 def p5(k):
  if pS=="none":
   return float(k)
  if pS=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oz(k,b)
 fstars=[p5(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":k7(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jY(freq):
 raw=s1(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def du(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hH(tj):
 items=sorted(tj.items())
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
def ia(freq):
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
def ej(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hH(freq);h_bits=dx(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fN(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def m5(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lP(seq):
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
def sn(seq,mE=None):
 parse=lP(seq);v=(len(set(seq))if mE is None else mE)
 literal=m5(max(v,1))
 bits=sum(m5(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=m5(max(parse["dict_size"],1))
 return parse,float(bits)
def so(seq):
 n=len(seq);freq=jq(seq)
 h_bits=(dx(freq)/math.log(2)if n else 0.0);parse,bits=sn(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def mr(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jW(seq):
 sent="__sentinel__";sL=set(seq)
 while sent in sL:
  sent+="_"
 return sent
def ih(ranks):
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
def ce(ranks):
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
def l7(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sX(seq):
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
def pE(seq,gl="first",qE=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=mr)
 if gl=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=ce([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jW(seq);ext=seq+[sent]
  if gl=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=ih([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sX(last)
 if qE is not None:
  hU=list(qE)
 elif sent is not None:
  hU=[sent]+alphabet
 else:
  hU=alphabet
 mtf=l7(last,hU)
 h_mtf_bits=bW(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bW(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 nc=[];idx=primary_index
 for _ in range(m):
  nc.append(last[idx]);idx=lf[idx]
 sQ=nc[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sQ==ext,}
def qU(seq,n8=2,method="C",mB=True,qC=None):
 seq=list(seq);n=len(seq);te=len(set(seq))
 tf=(te if qC is None else qC)
 contexts={o:{}for o in range(n8+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jK=None
  for order in range(n8,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rR=contexts[order].get(ctx)
   if not rR:
    escape_counts[order]+=1
    continue
   total=sum(rR.values());distinct=len(rR);c=rR.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jK=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jK is None:
   jK= -1;prob*=(1/tf if tf>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jK)
  if mB or jK<0:
   top=n8
  else:
   top=jK
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rR=contexts[order].setdefault(ctx,Counter());rR[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nW(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pO(seq,n7=2,alpha=0.5,prior=0.5,kI=None):
 seq=list(seq);n=len(seq);te=len(set(seq))
 td=(te if kI is None else kI);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sB(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(n7,t)+1)]
  for ctx in path:
   sB(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*td)if td>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jR=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if td>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*td))
  m8=None;m7=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==n7:
    new_pw=node["log_pe"]
   else:
    if m8 is not None:
     node["sum_child"]+=(m7-m8)
    new_pw=nW(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;m8,m7=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jR;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qH(node,depth,n7=2,prior=0.5):
 if depth==n7:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jO(seq,tie="min_repr",kY="overlap",oK=2,cap=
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
  if kY=="nonoverlap":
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
  if best<oK:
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
def fV(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fV(a,rules)+fV(b,rules)
def fg(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jO(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*m5(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pU(seq,alpha0=0.5,oK=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def oc(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[oc(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  cf=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=oK and(not guard or cf>st["tc"][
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
def oo(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gS(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pd(freq,m,alloc="primary"):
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
def oq(seq,m=None,alloc="primary",e0="asc",sb=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=jq(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if e0=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gS(freq)
 q=pd(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oe=(list(range(n))if sb else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oe:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rZ=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rZ+math.log2(x_final)
 else:
  total_bits=float(8*(rZ+flush))
 stack=list(emitted);dstate=x_final;decoded=[];rh=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   rh[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=rh[slot]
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
 p1=list(reversed(seq))if sb else list(seq)
 decode_ok=bool(ok and decoded==p1)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rZ,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rZ-len
  (stack),"decoded":decoded}
def gT(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def oI(seq,table_l=None,alloc="primary",e0="asc",
 sb=False,end_state=None,ie=None,spread=2654435761):
 seq=list(seq);freq=jq(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if e0=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gS(freq)
 q=pd(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gT(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 oe=(list(range(n))if sb else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oe:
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
 initial=cur;rZ=sum(nb_by_pos)
 if ie is None:
  ie=r_bits
 total_bits=float(ie+rZ)if n else 0.0;stack=list(emitted)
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
 p1=list(reversed(seq))if sb else list(seq)
 decode_ok=bool(ok and decoded==p1 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rZ,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rZ if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def f4(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def f3(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=f4(m)
 return q+1+(b-1 if rem<cutoff else b)
def eg(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=f4(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def gi(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gS(freq)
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
def jt(ids,op="freq_desc",r9=None,unary="zeros_one"):
 ids=list(ids);freq=jq(ids);order=gi(ids,freq,op)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if r9 is not None:
  m_star=r9
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(f3(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[f3(r,m_star)for r in occ_ranks]
 codewords={x:eg(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=f4(m_star);ok=True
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
def ed(v):
 return 2*(v.bit_length()-1)+1
def ec(v):
 fl=v.bit_length()-1
 return ed(fl+1)+fl
def ee(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fZ(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def e9(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def e5(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return e9(fl+1)+suffix
def fd(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cg(v):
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
def fn(v):
 return"0"*(v-1)+"1"
il=(("delta",e5,ec),("gamma",
 e9,ed),("omega",fd,ee)
 ,("fibonacci",cg,fZ),("unary",fn,
 lambda v:v))
def fz(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fy(bits,pos):
 head,pos=fz(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fA(bits,pos):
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
er={"delta":fy,"gamma":fz,"omega":
 fA}
def k4(ids,op="freq_desc",offset=0):
 ids=list(ids);freq=jq(ids);order=gi(ids,freq,op)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in il:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=er[label](bits,pos)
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
def me(freq,limit=10,nN=False,rk=False,
 fa=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else m5(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gS(freq);rank={x:i for i,x in enumerate(asc)}
 def s5(x):
  return-rank[x]if rk else rank[x]
 s6=[(freq[x],0,s5(x),x)for x in asc]
 s6.sort(key=lambda t:(t[0],t[1],t[2]))
 if fa:
  queue=sorted(s6,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(s6)
 for _level in range(used,1,-1):
  qP=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qP.append((a[0]+b[0],1,len(qP),(a,b)))
  merged=s6+qP
  merged.sort(key=lambda t:(t[0],-t[1]if nN else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sI(ids,limit=10,**kw):
 ids=list(ids);freq=jq(ids)
 lengths,feasible,used=me(freq,limit,**kw);codewords={}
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
o2="\uffffNYT"
def pb(counts,distinct,l9,jy,f8):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or f8 is not None:
   weight=counts.get(x,0)+(f8 or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jy:
  heap.append((l9,0,o2,len(distinct),("leaf",o2)))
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
def ki(seq,bitstring,distinct,width,lG,l9,
 mj,f8):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  sg=(mj or f8 is not None or len(counts)<v)
  root,_paths,rF=pb(counts,distinct,l9,sg,
   f8)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==o2:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(lG):
    return False,pos,len(bitstring)-pos
   symbol=lG[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rH(seq,l9=1.0,mj=False,jz="id_asc",
 j7=False,gv=False,f8=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if j7:
  width=m5(v+1)
 else:
  width=m5(v)
 if jz=="first":
  lG=[]
  for x in seq:
   if x not in lG:
    lG.append(x)
 else:
  lG=list(distinct)
 qc={x:i for i,x in enumerate(lG)};counts={};rows=[];mZ=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jS=x in counts;hs=counts.get(x,0)
  if gv:
   counts[x]=hs+1
  sg=(mj or f8 is not None or len(counts)<v)
  _root,paths,rF=pb(counts,distinct,l9,sg,
   f8)
  if jS:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if f8 is not None or jS or gv:
   code=paths[x]
   if jS:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qJ=paths[o2];fixed=format(qc[x],"b").zfill(width)if width else""
   code=qJ+fixed;split[0]+=len(qJ);split[1]+=width
  if not jS:
   first_bits[x]=len(code)
  cum+=len(code);mZ.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jS,hs,code,len(code),cum))
  if not gv:
   counts[x]=hs+1
 bitstring="".join(mZ)
 f7=(mj or f8 is not None or len(counts)<v)
 _root,final_paths,final_depths=pb(counts,distinct,l9,
  f7,f8)
 if gv:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=ki(seq,bitstring,distinct,width,
   lG,l9,mj,f8)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fO(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=m5(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;se=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,o2,v,nyt))
  se(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pI=c1 or c2
   if pI:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pI))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def ky(seq,i,window,max_len,overlap,j4):
 n=len(seq);pC,best_d=0,0;su=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=su if overlap else min(su,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pC or(j4 and ell==pC and ell>0):
   pC,best_d=ell,d
   if pC==su and not j4:
    break
 return pC,best_d
def n3(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,j4=False,hL=True,l4=True,gb=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=m5(v)if v>1 else 0;lN=(1 if hL else 0)+width
 ni=m5(window)if window>1 else 0
 qh=m5(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,rE=ky(seq,i+1,window,max_len,overlap,j4
    )
   if pX>=ell+1:
    hz=True
  if hz:
   charge=lN;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if l4 else 0)+ni+qh);cum+=charge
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
def gM(seq,order):
 freq=jq(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gS(freq)
def lV(codes,initial,offset=0,cap=None,pG=None,l5=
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
  out.extend(cur);skip=(l5 is not None and len(prev)>=l5)
  if not skip:
   if cap is not None and pG=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pG=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qy(seq,order="sorted",offset=0,cap=None,pG=None,
 l5=None,mG="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gM(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if l5 is not None and len(w)>=l5:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pG=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pG=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rG,sA in raw:
  if mG=="fixed_final":
   width=m5(max(2,final_size))
  elif mG=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,m5(vv))
  elif mG=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,m5(sA+1))
  else:
   width=max(1,m5(sA))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sA),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sA))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lV([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pG=pG,l5=l5)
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
 feasible=m<=(1<<limit);mC=limit if feasible else m5(m)
 order={x:i for i,x in enumerate(alphabet)}
 s6=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(s6)
 for _level in range(mC,1,-1):
  qP=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qP.append((a[0]+b[0],1,len(qP),(a,b)))
  queue=sorted(s6+qP,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def km(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hw(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,j4=False,header_mode="primary",jd=4,qA=15,
 p4=False,lt=False,pH=False,hN=False,
 cK=None):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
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
 if pH:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bO(freq,alphabet,qA)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=km(lengths,alphabet)
  qn={x:codes[x]for x in ll_alphabet if x in codes}
  k3={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if p4:
   w_ll=m5(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bO(ll_freq,ll_alphabet,qA)
  if lt:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bO(dist_freq,dist_alphabet,qA)
  qn=km(ll_lengths,ll_alphabet)
  k3=km(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pH:
  header=3+jd*len(alphabet)
 else:
  lO=(len(ll_alphabet)if cK is None else
   cK)
  header=(3+jd*lO+jd*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kJ=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kJ.append(qn[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kJ.append(qn[("len",ell)])
   kJ.append(k3[arg])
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
 kJ.append(qn[("eob",)]);bits="".join(kJ)
 rev_ll={c:x for x,c in qn.items()}
 q4={c:x for x,c in k3.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in q4),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in q4:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=q4[hit_d]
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
def dF(seq,pos,f0,mode):
 if mode=="single":
  return 0
 if f0:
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
  if f0:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def b3(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def i3(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,j4=False,hr="primary",ov=4,jd=4
 ,header_mode="primary",qA=15,hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hp=[];sH=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sH.append((start,arg))
  else:
   oC=sH[0][0]if sH else start
   hp.append((oC,list(sH),ell,arg));sH=[]
 if sH:
  hp.append((sH[0][0],list(sH),0,0))
 n_ctx=b3(hr);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};f0=True
 for _start,lits,_ell,_d in hp:
  for pos1,sym in lits:
   ctx=dF(seq,pos1-1,f0,hr);f0=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bO(lit_freq[c],distinct,64 if qA is
  None else qA)for c in range(n_ctx)]
 nR=[km(lit_lengths[c],distinct)for c in range(n_ctx)]
 na=sorted({(len(lits),ell)for _s,lits,ell,_d in hp})
 cmd_alphabet=na+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hp:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bO(cmd_freq,cmd_alphabet,64 if qA is
  None else qA)
 m9=km(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(ov)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*ov;explicit=0;hn=[]
 for _s,_lits,ell,d in hp:
  if not ell:
   hn.append(None)
   continue
  if ov and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;hn.append(sym)
  if ov:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:ov]
 dist_lengths=bO(dist_freq,dist_alphabet,64 if qA
  is None else qA)
 k3=km(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jd*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kJ=[]
 for idx,(start,lits,ell,d)in enumerate(hp,1):
  pair=(len(lits),ell);rP=cmd_lengths[pair];kJ.append(m9[pair])
  ql=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   ql.append(ln);kJ.append(nR[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pT=0
  if ell:
   sym_d=hn[idx-1];pT=dist_lengths[sym_d]
   kJ.append(k3[sym_d]);kX=start+len(lits)
   for j in range(ell):
    allocated[kX-1+j]+=(rP+pT)/ell
    covered_counts[seq[kX-1+j]]+=1
  charge=rP+sum(ql)+pT;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rP,
   pT,tuple(ql),sum(ql),charge,payload))
  ht=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);ht+=seq[cs-1:cs-1+ell]
  for x in set(ht):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kJ.append(m9[("eob",)]);bits="".join(kJ)
 sT={c:x for x,c in m9.items()}
 sU=[{c:x for x,c in codes.items()}for codes in nR]
 q4={c:x for x,c in k3.items()}
 ss=max((len(c)for c in sT),default=0)
 sv=[max((len(c)for c in rev),default=0)for rev in sU]
 qB=max((len(c)for c in q4),default=0)
 def qZ(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pR=[];cE=True
 while True:
  sym,pos2=qZ(sT,pos,ss)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hr=="single":
    ctx=0
   elif cE:
    base=0;ctx=(2*base+(len(decoded)%2)if hr=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hr=="primary":
     ctx=base
    elif hr=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cE=False;lit,pos2=qZ(sU[ctx],pos,sv[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qZ(q4,pos,qB)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pR):
     ok=False
     break
    d=pR[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if ov:
    pR=[d]+[x for x in pR if x!=d];pR=pR[:ov]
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
def ko(tj,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 s9=sum(tj.get(x,0)for x in alphabet)
 if rest<=0 or s9<=0:
  return q
 raw={x:rest*tj.get(x,0)/s9 for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tj.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def o1(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,j4=False,ov=3,fse_l=4096,hM="fse",
 jd=4,header_mode="primary",qA=15,hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rc=[];sH=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sH.append((start,arg))
  else:
   oE=sH[0][0]if sH else start
   rc.append((oE,list(sH),ell,arg));sH=[]
 if sH:
  rc.append((sH[0][0],list(sH),0,0))
 f9=[];jC=[]
 for _s,lits,_ell,_d in rc:
  for pos1,sym in lits:
   f9.append(pos1);jC.append(sym)
 lit_n=len(jC);lit_freq=Counter(jC);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=ko(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,64 if qA is
   None else qA)
  for pos1,sym in zip(f9,jC):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jr=list(jC);fse_ok=True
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
   x=jC[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[f9[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jr=[]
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
   jr.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jr==jC and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in rc})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in rc);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in rc if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in rc if ell);ring=[]
 ring_hits=[0]*ov;explicit=0;repeat_n=0;mn=[]
 for _s,_lits,ell,d in rc:
  if not ell:
   mn.append(None)
   continue
  if ov and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  mn.append(sym)
  if ov:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:ov]
 mc={s for s in mn if s}
 of_alphabet=([("R",k+1)for k in range(ov)if("R",k+1)in mc
  ]+sorted((s for s in mc if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in mn if s)
 limit=64 if qA is None else qA
 ll_lengths=bO(ll_freq,ll_alphabet,limit)
 ml_lengths=bO(ml_freq,ml_alphabet,limit)
 of_lengths=bO(of_freq,of_alphabet,limit)
 qn=km(ll_lengths,ll_alphabet)
 qD=km(ml_lengths,ml_alphabet)
 qM=km(of_lengths,of_alphabet)
 cH=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jd*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cH)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ra=0;k0=0;kJ=[];jj=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(rc,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=mn[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jj
  if ell:
   kX=start+ll
   for j in range(ell):
    allocated[kX-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kX-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;k0+=charge
  ra+=ll_len+ml_len+of_len;kJ.append(qn[ll])
  if ell:
   kJ.append(qD[ell]);kJ.append(qM[of_sym])
  kV=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kV,lit_nb,ll_len,ml_len,
   of_len,charge,k0))
  ht=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ht+=seq[cs-1:cs-1+ell]
  for x in set(ht):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];ra+=eob_len;kJ.append(qn[("eob",)])
 bits="".join(kJ);payload=lit_bits+ra
 rev_ll={c:x for x,c in qn.items()};rev_ml={c:x for x,c in qD.items()}
 rev_of={c:x for x,c in qM.items()}
 def qZ(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nT=list(jr);pos=0;ok=fse_ok;pR=[]
 while ok:
  sym,pos2=qZ(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nT):
   ok=False
   break
  decoded.extend(nT[:ll]);nT=nT[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qZ(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qZ(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pR):
    ok=False
    break
   d=pR[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if ov:
   pR=[d]+[x for x in pR if x!=d];pR=pR[:ov]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nT and pos==ra==len(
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
def qr(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,j4=False,hW=16,hM="fixed",mv=
 8,header_mode="primary",hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 width_v=max(1,m5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rc=[];sH=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sH.append((start,arg))
  else:
   oE=sH[0][0]if sH else start
   rc.append((oE,list(sH),ell,arg));sH=[]
 if sH:
  rc.append((sH[0][0],list(sH),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in rc for _p,sym in lits)
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nx(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k0=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(rc,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*nx(ll);ml_ext=8*nx(ell-4)if ell else 0
  qN=hW if ell else 0
  charge=(mv+ll_ext+ml_ext+qN+lit_bits);k0+=charge
  split["token"]+=mv;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qN;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kX=start+ll;per=(mv+ll_ext+ml_ext+qN)/ell
   for j in range(ell):
    allocated[kX-1+j]+=per;covered_counts[seq[kX-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mv,lit_bits,ll_ext,ml_ext,
   qN,charge,k0))
  ht=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ht+=seq[cs-1:cs-1+ell]
  for x in set(ht):
   covering_counts[x]+=1
 payload=k0;decoded=[]
 nT=[sym for _s,lits,_e,_d in rc for _p,sym in lits];ok=True
 for _start,lits,ell,d in rc:
  ll=len(lits)
  if ll>len(nT):
   ok=False
   break
  decoded.extend(nT[:ll]);nT=nT[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nT)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def j2(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,j4=False,nd="cheapest",hM="fixed",
 gf="primary",rl="primary",hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 width_v=max(1,m5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 np=[];sH=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sH.append((start,arg))
  else:
   if sH:
    np.append((sH[0][0],list(sH),0,0));sH=[]
   np.append((start,[],ell,arg))
 if sH:
  np.append((sH[0][0],list(sH),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in np for _p,sym in lits)
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oH(ll):
  if rl=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def i8(ell,d):
  if nd=="copy2":
   return 24,"copy_2"
  if nd=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gf!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k0=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(np,1):
  if lits:
   ll=len(lits);tag=8*oH(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;k0+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    k0))
   ht=[sym for _p,sym in lits]
  else:
   charge,label=i8(ell,d);k0+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,k0))
   ht=seq[start-1:start-1+ell]
  for x in set(ht):
   covering_counts[x]+=1
 payload=k0;decoded=[]
 nT=[sym for _s,lits,_e,_d in np for _p,sym in lits];ok=True
 for _start,lits,ell,d in np:
  ll=len(lits)
  if ll>len(nT):
   ok=False
   break
  decoded.extend(nT[:ll]);nT=nT[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nT)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qx(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,j4=False,nd="cheapest",hM="fixed",
 header_mode="primary",rl="primary",hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 width_v=max(1,m5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 np=[];sH=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sH.append((start,arg))
  else:
   if sH:
    np.append((sH[0][0],list(sH),0,0));sH=[]
   np.append((start,[],ell,arg))
 if sH:
  np.append((sH[0][0],list(sH),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in np for _p,sym in lits)
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oH(ll):
  if rl=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def i8(ell,d):
  if nd=="medium":
   return 24,"medium_copy"
  if nd=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lA=0
 if header_mode!="excluded":
  lA=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k0=0
 split={"header":lA//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lA//2}
 for idx,(start,lits,ell,d)in enumerate(np,1):
  if lits:
   ll=len(lits);tag=8*oH(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;k0+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    k0))
   ht=[sym for _p,sym in lits]
  else:
   charge,label=i8(ell,d);k0+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,k0))
   ht=seq[start-1:start-1+ell]
  for x in set(ht):
   covering_counts[x]+=1
 payload=k0;decoded=[]
 nT=[sym for _s,lits,_e,_d in np for _p,sym in lits];ok=True
 for _start,lits,ell,d in np:
  ll=len(lits)
  if ll>len(nT):
   ok=False
   break
  decoded.extend(nT[:ll]);nT=nT[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lA+payload;ok=bool(ok and decoded==seq and not nT)
 return{"total":total,"header":lA,"preamble":lA,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def n0(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,j4=False,q0=4,hM="fixed",header_mode=
 "primary",hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 width_v=max(1,m5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lz=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k0=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];ou= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;ht=[arg]
  else:
   d=arg;qi=m5(ell)
   if q0>0 and d in ring:
    ou=ring.index(d);charge=4+qi;split["rep_match"]+=charge
   else:
    ou= -1;charge=20+qi;split["explicit_match"]+=charge
   if q0>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[q0:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   ht=seq[start-1:start-1+ell]
  k0+=charge
  elements.append((idx,kind,start,ell,d,ou,charge,k0))
  for x in set(ht):
   covering_counts[x]+=1
 payload=k0;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lz+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lz,"preamble":lz,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qv(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,j4=False,sV=32,hM="fixed",header_mode=
 "primary",oK=8,hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 width_v=max(1,m5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hN:
   raw.append(("literal",i));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sV):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k0=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;h3=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+h3;split["control"]+=8;split["literal_payload"]+=h3
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   ht=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,k0+charge))
  else:
   _k,start,d,ell=item
   if ell<=oK:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ht=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,k0+charge))
  k0+=charge
  for x in set(ht):
   covering_counts[x]+=1
 payload=k0;decoded=[];ok=True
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
def nZ(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,j4=False,block=8,hM="fixed",header_mode=
 "primary",match_charge=16,hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 width_v=max(1,m5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hN:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sh=len(raw)
 blocks=(sh+block-1)//block if sh else 0;full_blocks=sh//block
 partial_items=sh%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();k0=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  i1=block if idx<=full_blocks*block else partial_items
  l3=8.0/i1 if i1 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+l3
   allocated[start]+=charge;ht=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+l3;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ht=seq[start:start+ell]
  k0+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),k0 if k0!=int(k0)else int(
   k0)))
  for x in set(ht):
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
def n2(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,j4=False,block=8,hM="fixed",header_mode=
 "primary",match_charge=16,hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 width_v=max(1,m5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hN:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ky(seq,i,window,max_len,overlap,j4)
  hz=ell<min_match
  if lazy and not hz and i+1<n:
   pX,_dn=ky(seq,i+1,window,max_len,overlap,j4)
   if pX>=ell+1:
    hz=True
  if hz:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sh=len(raw)
 blocks=(sh+block-1)//block if sh else 0;full_blocks=sh//block
 partial_items=sh%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();k0=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  i1=block if idx<=full_blocks*block else partial_items
  l3=8.0/i1 if i1 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+l3
   allocated[start]+=charge;ht=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+l3;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ht=seq[start:start+ell]
  k0+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),k0 if k0!=int(k0)else int(
   k0)))
  for x in set(ht):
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
def gL(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def lS(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,j4=False,block=8,hM="fixed",header_mode=
 "primary",match_charge=16,hN=False,cI=None):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 width_v=max(1,m5(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hN:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cI if cI else gL(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=ky(chunk,i,eff_w,cap,overlap,j4);hz=ell<min_match
   if lazy and not hz and i+1<len(chunk):
    lb2=cI if cI else gL(i+1)
    pX,_dn=ky(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,j4)
    if pX>=ell+1:
     hz=True
   if hz:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hM=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 em=[0]*len(chunks)
 for item in raw:
  em[item[0]]+=1
 blocks=sum((c+block-1)//block for c in em)
 full_blocks=sum(c//block for c in em)
 partial_blocks=sum(1 for c in em if c%block)
 partial_items=em[-1]%block if em else 0;pK=Counter()
 i2=[];lH=[]
 for item in raw:
  ci=item[0];h4=pK[ci];pK[ci]+=1;bi=h4//block
  lH.append((ci,bi))
 i0=Counter(lH);block_starts=[];jT=set()
 for item,key in zip(raw,lH):
  if key not in jT:
   jT.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k0=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 ff=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  l3=8.0/i0[lH[idx-1]]
  hG=(16.0/em[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+l3+hG;allocated[start]+=charge
   ht=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+l3+hG
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ht=seq[start:start+ell]
  ff[ci]+=base;k0+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),k0 if k0!=int(k0)else
   int(k0)))
  for x in set(ht):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rK=(em[ci]+block-1)//block
  ff[ci]+=8*rK+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),em[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),ff[ci])for ci in range(len(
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
def mQ(of,ring,jP):
 if jP and of in ring:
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
 if jP:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qz(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,j4=False,jP=True,hM=
 "huffman",header_mode="primary",le=0,hN=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 qc={x:i for i,x in enumerate(distinct)}
 width_v=max(1,m5(v))if v>1 else 1
 kL=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kL):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hN:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qc[block[i]],None
     ))
    i+=1
    continue
   ell,d=ky(block,i,window,max_len,overlap,j4)
   hz=ell<min_match
   if lazy and not hz and i+1<len(block):
    pX,_dn=ky(block,i+1,window,max_len,overlap,j4)
    if pX>=ell+1:
     hz=True
   if hz:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qc[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mQ(d,ring,jP);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 el=[0]*len(kL)
 for item in raw:
  el[item[0]]+=1
 hR=[];fb=[];block_headers=[]
 for bi in range(len(kL)):
  items=[r for r in raw if r[0]==bi];n6=Counter(r[9]for r in items)
  qj=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hH(n6);ll,_,_=hH(qj)
  hR.append(ml);fb.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   n6)+4*len(qj))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k0=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fe=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hM=="fixed":
   n5=width_v
  else:
   n5=hR[bi][sym]
  jA=fb[bi][ls]if ls is not None else 0
  ld=extra+(le if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=n5;split["length_tree"]+=jA
  split["extra_offset"]+=ld;iW=n5+jA+ld
  element_bases.append(iW)
  hG=(block_headers[bi]/el[bi]if el[
   bi]else 0.0)
  charge=iW+hG
  if kind=="literal":
   allocated[start]+=charge;ht=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ht=seq[start:start+ell]
  fe[bi]+=iW;k0+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),k0 if k0!=int(
   k0)else int(k0)))
  for x in set(ht):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kL):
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
     if jP:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jP:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),el[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fe[bi])for bi in range(len(
  kL)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kL),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hR),"length_distinct":sum(
  len(x)for x in fb),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def b4(sW):
 bits=bin(sW+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kM(seq,block_size=4096,ta=True,tb=True,tc=True
 ,fh=False,group_size=50,header_mode="primary",jm=
 False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq))
 kL=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sy=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hF=0;k0=0.0;decoded=[];ok=True
 for bi,block in enumerate(kL):
  base=bi*block_size;e2=gS(set(block));sent=jW(block)
  if fh:
   alphabet=[sent]+e2
  else:
   alphabet=e2+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if ta:
   ext=block+[sent];order=ce([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   i9=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   i9=[base+j for j in range(len(block))]
  if tb:
   mtf=l7(last,alphabet)
  else:
   mtf=[]
  sy.extend(mtf)
  d5=([ln for val,ln in sX(mtf)if val==0]if tb
   else[])
  zero_runs.extend(d5);coded=[]
  if tb:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tc:
     sW=1
     while j+sW<len(mtf)and mtf[j+sW]==0:
      sW+=1
     cover=tuple(range(j,j+sW))
     for sym in b4(sW):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sW
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;i6=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;i6=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if jm:
   width=max(1,m5(i6))if i6>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    i6)}
   ms=0
  else:
   lengths=bO(freq,list(range(i6)),20);ms=5
   qV=lengths[0]
   for sym in range(i6):
    ms+=1+2*abs(lengths[sym]-qV);qV=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(i6))
  groups= -(-len(coded)//group_size);hF+=groups;gk=3+15+groups
  jv=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  kW=sum(lengths[sym]for sym,_k,_c in coded)
  qO=(jv+gk+ms);block_headers.append(jv)
  block_overheads.append(qO);split["block_header"]+=jv
  split["selector"]+=gk;split["table_header"]+=ms
  split["coded"]+=kW
  per_block.append((bi,len(block),a_size,primary_index,len(
   d5),len(coded),groups,qO+kW))
  spread=(qO+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qO/len(coded);k0+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),k0 if k0!=int(k0)else
    int(k0)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);ox=set()
   for j in cover:
    pos=i9[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;ox.add(seq[pos])
   for x in ox:
    covering_counts[x]+=1
  if tb:
   for j,v in enumerate(mtf):
    if v==0 and i9[j]is not None:
     covered_counts[seq[i9[j]]]+=1
  s6=[sym for sym,_k,_c in coded]
  if jm:
   bitstr="".join(format(sym,"b").zfill(width)for sym in s6)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=km(lengths,list(range(i6)))
   bitstr="".join(codes[sym]for sym in s6)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=s6 or consumed!=kW:
   ok=False
  if tb:
   sz=[];sH=[]
   for sym in got:
    if sym==eob:
     break
    if tc and sym in(0,1):
     sH.append(sym)
     continue
    if sH:
     sW=sum((d+1)*(1<<k)for k,d in enumerate(sH))
     sz.extend([0]*sW);sH=[]
    sz.append(0 if sym==0 else sym-1)
   if sH:
    sW=sum((d+1)*(1<<k)for k,d in enumerate(sH))
    sz.extend([0]*sW)
   lst=list(alphabet);qg=[]
   for idx in sz:
    x=lst[idx];qg.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qg=[alphabet[sym]for sym in got if sym!=eob]
  if ta:
   starts={}
   for pos,x in enumerate(sorted(qg,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qg:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   nc=[];idx=primary_index
   for _ in range(len(qg)):
    nc.append(qg[idx]);idx=lf[idx]
   sQ=nc[::-1];m0=sQ[:-1]
   if sQ!=ext:
    ok=False
  else:
   m0=qg
  if m0!=block:
   ok=False
  decoded.extend(m0)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kL),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sy,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hF,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def d0(value):
 return 8*(-(-max(1,value.bit_length())//7))
def tk(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,j4=False,q0=4,dj=
 False,cU=True,kR="choice",container_mode=
 "primary",ga=2):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 wlit=max(1,m5(v))if v else 0
 kT=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;k0=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kT):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=ky(chunk,i,window,max_len,overlap,j4)
   hz=ell<min_match
   if lazy and not hz and i+1<m:
    pX,_dn=ky(chunk,i+1,window,max_len,overlap,j4)
    if pX>=ell+1:
     hz=True
   if hz:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mv=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=ga+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qi=m5(ell)
    if q0>0 and arg in ring:
     slot=ring.index(arg);charge=4+qi;tkind="rep_match"
    else:
     slot= -1;charge=20+qi;tkind="explicit_match"
    if q0>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[q0:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mv+=charge
  props=8 if(cU or ci==0)else 0;jE=40+props
  hQ=mv+32;gs=24;fp=m*wlit
  if kR=="uncompressed":
   choice="uncompressed"
  elif kR=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jE+hQ<=gs+
    fp else"uncompressed")
  if dj or ci==0:
   reset="dict+state+props"
  elif cU:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   jv=jE;h3=hQ
  else:
   jv=gs;h3=fp;reset="uncompressed"
  chunk_headers+=jv;chunk_payloads+=h3
  sZ=(gs+fp-jv-h3)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jv,h3,sZ))
  counts[choice+"_chunk"]+=1;spread=jv/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   k5=32/m
   for t in range(m):
    allocated[base+t]+=k5
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;k0+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,k0))
    element_bases.append(charge);ht=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(ht):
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
   k0+=h3
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    h3,k0))
   element_bases.append(h3)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kP=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kP)//8
  )
 varints=(d0(1),d0(unpadded),d0(n)
  )
 nL=8+sum(varints);lF=nL+(-nL)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kP,"index":lF,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kT),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
ew=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dC=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dB=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cW=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def c7(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(ew)-1):
  if ew[idx]<=ml<ew[idx+1]:
   return(257+idx,ew[idx],dC[idx])
 return 285,258,0
def cn(of):
 of=min(max(of,1),32768)
 for idx in range(len(dB)-1):
  if dB[idx]<=of<dB[idx+1]:
   return(idx,dB[idx],cW[idx])
 return(29,dB[29],cW[29])
def mO(lengths):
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
def nE(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j4=False,kK="dynamic",container_mode="primary",
 jG=None,cJ=0):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 wlit=max(1,m5(v))if v else 0
 if jG:
  chunks=[seq[i:i+jG]for i in range(0,n,jG)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 k0=0;decoded=[];ok=True;p3=tuple(0 for _ in range(286))
 lm=tuple(0 for _ in range(30));p2=tuple(0 for _ in range(19))
 nz=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jG if jG else 0);m=len(chunk)
  e4=gS(set(chunk))
  sym_of={x:i for i,x in enumerate(e4)};raw=[]
  if kK=="stored":
   raw=[]
  elif kK=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ky(chunk,i,window,max_len,overlap,j4);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pX,_dn=ky(chunk,i+1,window,max_len,overlap,j4
      )
     if pX>=ell+1:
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
    ll_freq[c7(ell)[0]]+=1;dist_freq[cn(arg)[0]]+=1
  if kK!="stored":
   ll_freq[256]+=1
  if kK in("dynamic","static"):
   hO=bO(ll_freq,list(range(286)),15)
   e6=bO(dist_freq,list(range(30)),15)
  elif kK=="fixed":
   hO={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   e6={x:5 for x in range(30)}
  else:
   hO={x:0 for x in range(286)};e6={x:0 for x in range(30)}
  sm=[hO[x]for x in range(286)]
  nj=[e6[x]for x in range(30)]
  if kK in("dynamic","static"):
   rle=mO(sm+nj);rO=Counter(sym for sym,_t,_e in rle)
   hm=bO(rO,list(range(19)),7)
   table=sum(hm[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kK=="fixed":
   rle=[];hm={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hm={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   p3=tuple(sm);lm=tuple(nj)
   p2=tuple(hm[x]for x in range(19));nz=list(rle)
  mv=0;l6=0;hS=0
  if kK=="stored":
   mv=m*wlit;k0+=mv
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mv,
    k0))
   element_bases.append(mv)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hO[sym_of[arg]];l6+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=c7(ell);dsym,_db,dextra=cn(arg)
     charge=(hO[lsym]+lextra+e6[dsym]+dextra);hS+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ht=chunk[start:start+ell]
     for x in set(ht):
      covering_counts[x]+=1
     for x in ht:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mv+=charge;k0+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k0))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pZ=(0 if kK=="stored"else hO[256])
  if kK!="stored":
   k0+=pZ
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pZ,
    k0))
   element_bases.append(pZ);counts["eob"]+=1
  if kK=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mv+pZ))%8
  gzip_header=80+cJ;trailer=64;go=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   go=0
  hT=(gzip_header+block_header+go+mv+
   pZ+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=go;split["tokens"]+=mv;split["eob"]+=pZ
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,l6+hS,l6,hS
   ,gzip_header,block_header,go,mv,pZ,padding,
   trailer,hT))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":p3
  ,"dist_lengths":lm,"cl_lengths":p2,"rle":nz,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oZ(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j4=False,kK="dynamic",container_mode="primary",
 jG=None,cJ=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 wlit=max(1,m5(v))if v else 0
 if jG:
  chunks=[seq[i:i+jG]for i in range(0,n,jG)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 k0=0;decoded=[];ok=True;p3=tuple(0 for _ in range(286))
 lm=tuple(0 for _ in range(30));p2=tuple(0 for _ in range(19))
 nz=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jG if jG else 0);m=len(chunk)
  e4=gS(set(chunk))
  sym_of={x:i for i,x in enumerate(e4)};raw=[]
  if kK=="stored":
   raw=[]
  elif kK=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ky(chunk,i,window,max_len,overlap,j4);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pX,_dn=ky(chunk,i+1,window,max_len,overlap,j4
      )
     if pX>=ell+1:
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
    ll_freq[c7(ell)[0]]+=1;dist_freq[cn(arg)[0]]+=1
  if kK!="stored":
   ll_freq[256]+=1
  if kK in("dynamic","static"):
   hO=bO(ll_freq,list(range(286)),15)
   e6=bO(dist_freq,list(range(30)),15)
  elif kK=="fixed":
   hO={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   e6={x:5 for x in range(30)}
  else:
   hO={x:0 for x in range(286)};e6={x:0 for x in range(30)}
  sm=[hO[x]for x in range(286)]
  nj=[e6[x]for x in range(30)]
  if kK in("dynamic","static"):
   rle=mO(sm+nj);rO=Counter(sym for sym,_t,_e in rle)
   hm=bO(rO,list(range(19)),7)
   table=sum(hm[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kK=="fixed":
   rle=[];hm={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hm={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   p3=tuple(sm);lm=tuple(nj)
   p2=tuple(hm[x]for x in range(19));nz=list(rle)
  mv=0;l6=0;hS=0
  if kK=="stored":
   mv=m*wlit;k0+=mv
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mv,
    k0))
   element_bases.append(mv)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hO[sym_of[arg]];l6+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=c7(ell);dsym,_db,dextra=cn(arg)
     charge=(hO[lsym]+lextra+e6[dsym]+dextra);hS+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ht=chunk[start:start+ell]
     for x in set(ht):
      covering_counts[x]+=1
     for x in ht:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mv+=charge;k0+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k0))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pZ=(0 if kK=="stored"else hO[256])
  if kK!="stored":
   k0+=pZ
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pZ,
    k0))
   element_bases.append(pZ);counts["eob"]+=1
  if kK=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mv+pZ))%8
  zlib_header=16+cJ;trailer=32;go=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   go=0
  hT=(zlib_header+block_header+go+mv+
   pZ+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=go;split["tokens"]+=mv;split["eob"]+=pZ
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,l6+hS,l6,hS
   ,zlib_header,block_header,go,mv,pZ,padding,
   trailer,hT))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":p3
  ,"dist_lengths":lm,"cl_lengths":p2,"rle":nz,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rz(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j4=False,kK="dynamic",container_mode="primary",
 jG=None,cJ=0):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 wlit=max(1,m5(v))if v else 0
 if jG:
  chunks=[seq[i:i+jG]for i in range(0,n,jG)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 k0=0;decoded=[];ok=True;p3=tuple(0 for _ in range(286))
 lm=tuple(0 for _ in range(30));p2=tuple(0 for _ in range(19))
 nz=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jG if jG else 0);m=len(chunk)
  e4=gS(set(chunk))
  sym_of={x:i for i,x in enumerate(e4)};raw=[]
  if kK=="stored":
   raw=[]
  elif kK=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ky(chunk,i,window,max_len,overlap,j4);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pX,_dn=ky(chunk,i+1,window,max_len,overlap,j4
      )
     if pX>=ell+1:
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
    ll_freq[c7(ell)[0]]+=1;dist_freq[cn(arg)[0]]+=1
  if kK!="stored":
   ll_freq[256]+=1
  if kK in("dynamic","static"):
   hO=bO(ll_freq,list(range(286)),15)
   e6=bO(dist_freq,list(range(30)),15)
  elif kK=="fixed":
   hO={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   e6={x:5 for x in range(30)}
  else:
   hO={x:0 for x in range(286)};e6={x:0 for x in range(30)}
  sm=[hO[x]for x in range(286)]
  nj=[e6[x]for x in range(30)]
  if kK in("dynamic","static"):
   rle=mO(sm+nj);rO=Counter(sym for sym,_t,_e in rle)
   hm=bO(rO,list(range(19)),7)
   table=sum(hm[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kK=="fixed":
   rle=[];hm={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hm={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   p3=tuple(sm);lm=tuple(nj)
   p2=tuple(hm[x]for x in range(19));nz=list(rle)
  mv=0;l6=0;hS=0
  if kK=="stored":
   mv=m*wlit;k0+=mv
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mv,
    k0))
   element_bases.append(mv)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hO[sym_of[arg]];l6+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=c7(ell);dsym,_db,dextra=cn(arg)
     charge=(hO[lsym]+lextra+e6[dsym]+dextra);hS+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ht=chunk[start:start+ell]
     for x in set(ht):
      covering_counts[x]+=1
     for x in ht:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mv+=charge;k0+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k0))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pZ=(0 if kK=="stored"else hO[256])
  if kK!="stored":
   k0+=pZ
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pZ,
    k0))
   element_bases.append(pZ);counts["eob"]+=1
  if kK=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mv+pZ))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cJ if mi==0 else 0;go=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   go=0
  hT=(local_header+central_directory+eocd+extra+block_header+
   go+mv+pZ+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=go;split["tokens"]+=mv;split["eob"]+=pZ
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,l6+hS,l6,hS
   ,local_header,block_header,go,mv,pZ,padding,
   central_directory,eocd,extra,hT))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":p3
  ,"dist_lengths":lm,"cl_lengths":p2,"rle":nz,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if kK=="stored"else 8)}
iv=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def iH(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(iv,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fL(header):
 return sum(header)
def rm(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",k9=None):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if k9:
  chunks=[seq[i:i+k9]for i in range(0,n,k9)]or[[]]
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
 fX=0;jg=0
 if fmt in("pax","longname"):
  fX=1;jg=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 d8=0;fQ=0;e3=0;jv=0;d9=0
 k0=0;decoded=[];ok=True;hC=None;lq=0;qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rj=m*wlit;data_bytes=dict_bytes+(rj+7)//8;data_bits=rj
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  hj=((data_bytes+511)//512)*512 if data_bytes else 0
  m3=hj-data_bytes
  hdr=iH(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hC=hdr;lq=data_bytes
  jv+=4096;d9+=8*hj;d8+=data_bits
  fQ+=byte_pad;e3+=m3;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=hj//512
  oj.append((ei,m,fmt,data_mode,m,4096,8*hj,8*m3+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   k0+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 pY=8*512*end_blocks
 subtotal_bytes=512*fX+(512 if fX else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in oj)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jM=8*record_bytes;ld=8*jg;nu=len(chunks)
 split={"header_name":800*nu,"header_rest":3296*nu,
  "extra_entry":ld,"data_bits":d8,"dictionary":8*
  dict_bytes*nu if data_mode=="dictionary"else 0,"byte_padding":
  fQ,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in oj)),"end_blocks":pY,"record_padding":
  jM}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=d8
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
 checksum=fL(hC)if hC else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":nu,
  "chunk_size":k9 or 0,"window":blocking,"per_chunk":tuple(
  oj),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":d9,"packed_bytes":
  d9//8,"metadata":{"bytes":total_bytes,"pack":nu,
  "unpack":end_blocks,"files":nu+fX,"name_bytes":len(
  name)},"lit_bits":d8,"rep_bits":fQ,"exp_bits":
  split["block_padding"],"uncomp_bits":jM,"files":nu+
  fX,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":lq,
  "data_blocks_bytes":((lq+511)//512)*512 if lq else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gA=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gE(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mM(fmt,lB,qF):
 total=lB+qF+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eO(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nf(seq,fmt="newc",trailer=True,archive_block=512,ob=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 k9=None):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if k9:
  chunks=[seq[i:i+k9]for i in range(0,n,k9)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  name=b"x"
 elif ob=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 d8=0;fQ=0;k0=0;decoded=[];ok=True;qT=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 lr=();lq=0;jk=0;e8=0;subtotal_bytes=0
 def jg(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def mT(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jg(kind)
  hdr,_vals=gE(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mM(fmt,len(hdr),len(ename));dpad=eO(fmt,len(edata))
  s8=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*s8
  subtotal_bytes+=s8;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  mT(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  hdr,vals=gE(name,data_bytes,fmt=fmt,check=check)
  npad=mM(fmt,len(hdr),len(name));dpad=eO(fmt,data_bytes)
  if ei==0:
   lr=vals;lq=data_bytes;jk=check;e8=dpad
  sq=6 if fmt!="binary"else 2;split["header_magic"]+=8*sq
  split["header_fields"]+=8*(len(hdr)-sq);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jc=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jc
  d8+=data_bits;fQ+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oj.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 if extra_entry=="hardlink":
  mT("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gE(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mM(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  iK=(-subtotal_bytes)%archive_block
 else:
  iK=0
 split["archive_padding"]=8*iK;total=sum(split.values())
 h3=d8
 if container_mode=="data_only":
  total=h3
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
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nu=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nu,"chunk_size":k9 or 0,"window":archive_block,
  "per_chunk":tuple(oj),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(lq+e8),
  "packed_bytes":lq+e8,"metadata":{"bytes":
  total_bytes,"pack":nu,"unpack":1 if trailer else 0,"files":
  nu+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":d8,"rep_bits":fQ,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  nu+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jk,"check_hex":"%08x"%jk,
  "data_bytes":lq,"data_padded_bytes":lq+e8,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":iK,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":lr,
  "header_hex":tuple("%08x"%x for x in lr),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":oj[0][5]//8 if oj else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
j9=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mK=b"!<arch>\n";es=b"!<thin>\n"
def kj(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gC(data_bytes):
 return data_bytes%2
def rI(seq,fmt="primary",ob="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",k9=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if k9:
  chunks=[seq[i:i+k9]for i in range(0,n,k9)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="x/"
 elif ob=="no_slash":
  member_name="identifiers"
 elif ob=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 d8=0;fQ=0;k0=0;decoded=[];ok=True;qT=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 lr=();f1=();lq=0;e8=0;lg=()
 fY=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mU(j3):
  nonlocal lg,fY
  hdr,vals,renders=kj("//",len(j3),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gC(len(j3));s8=60+len(j3)+dpad
  split["extra_member"]+=8*s8;counts["extra_member"]+=1;lg=vals
  fY=renders
 if fmt=="gnu"or ob=="long":
  mU((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=kj("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;lg=vals
  fY=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
   name_field="#1/11";mp=data_bytes+11;split["extra_member"]+=88
   dpad=gC(mp)
  elif fmt=="gnu"or ob=="long":
   name_field="/0";mp=data_bytes;dpad=gC(data_bytes)
  else:
   name_field=member_name;mp=data_bytes;dpad=gC(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=kj(name_field,mp,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   lr=vals;f1=renders;lq=data_bytes;e8=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;d8+=data_bits
  fQ+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  oj.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 total=sum(split.values());h3=0 if fmt=="thin"else d8
 if container_mode=="data_only":
  total=h3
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
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nu=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nu,"chunk_size":k9 or 0,"window":68,"per_chunk":tuple(
  oj),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else lq)+
  e8),"packed_bytes":(0 if fmt=="thin"else lq)+
  e8,"metadata":{"bytes":total_bytes,"pack":nu,
  "unpack":extra_n,"files":nu+extra_n,"name_bytes":len(member_name
  )},"lit_bits":d8,"rep_bits":fQ,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":nu+
  extra_n,"extra_n":extra_n,"archive_blocks":nu+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":lq,"check_hex":str(
  lq).ljust(10),"data_bytes":lq,"data_padded_bytes":
  lq+e8,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":e8,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":lr,
  "header_hex":f1,"trailer_vals":lg,"trailer_hex":
  fY,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eA=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dD=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mS(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gR(value):
 return len(mS(value))
def kC(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kB(fields):
 size=len(fields);body=mS(size)+fields;crc=kC(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dU(solid=False):
 fields=(mS(1)+mS(0)+mS(1 if solid else 0))
 return kB(fields)
def eU():
 fields=(mS(5)+mS(0)+mS(0))
 return kB(fields)
def dT(name,data_bytes,rr=None):
 if rr is None:
  rr=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rr,32,0,2,len(name_b))
 fields=b"".join(mS(x)for x in vals)+name_b;block,crc,size=kB(fields)
 renders=tuple(tuple(mS(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gR(size)),("type",1),(
  "header_flags",1),("data_size",gR(data_bytes)),("file_flags",
  1),("unpacked_size",gR(rr)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gR(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qX(seq,rar4=False,solid=False,extra_block=None,ob=
 "primary",container_mode="primary",data_mode="wlit",k9=None,
 gn=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if k9 or gn:
  size=k9 or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="x"
 elif ob=="long":
  member_name="a"*101
 elif ob=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 d8=0;fQ=0;k0=0;decoded=[];ok=True;qT=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 ji={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*ji[extra_block];counts["extra_member"]+=1
 first={};th=len(chunks)if gn else 1;oB=7 if rar4 else 8
 lY=13 if rar4 else 8;split["signature"]+=8*oB*th
 split["main_header"]+=8*lY*th;split["end_header"]+=64*th
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  directory=ob=="directory";stored=0 if directory else data_bytes
  rr=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dT(member_name,stored,
   rr)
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
  d8+=data_bits;fQ+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oj.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 total=sum(split.values())
 h3=0 if ob=="directory"else d8
 if container_mode=="data_only":
  total=h3
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  nm=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in nm)
  for k in nm:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nu=len(chunks);total_bytes=total//8
 main_block,main_crc,l0=dU(solid)
 ns,r4,nt=eU()
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nu,"chunk_size":(k9 or 4096)if(k9 or
  gn)else 0,"window":51,"per_chunk":tuple(oj),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":nu,"unpack":extra_n,
  "files":nu+extra_n,"name_bytes":len(member_name)},"lit_bits":
  d8,"rep_bits":fQ,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":nu+extra_n,"extra_n"
  :extra_n,"archive_blocks":nu+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mS(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+nu+extra_n+(2*(th-1)if gn else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,l0,r4,nt),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,nt,r4),
  "trailer_hex":tuple(tuple(mS(x))for x in(5,0,0)),"magic":
  dD if rar4 else eA,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
et=tuple(b"MSCF")
def pl(value):
 return int(value).to_bytes(2,"little")
def pm(value):
 return int(value).to_bytes(4,"little")
def pF(seq,gr=0,reserved_area=False,om=False,
 set_id=0,nK=0,ob="primary",container_mode="primary",
 data_mode="wlit",k9=None,jn=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9 or jn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="x"
 elif ob=="long":
  member_name="a"*101
 elif ob=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=ob=="directory";files=len(chunks)
 folders=files if jn else 1
 jg=12 if reserved_area else 24 if om else 0
 extra_n=1 if reserved_area else 2 if om else 0
 flags=0x0004 if reserved_area else 0x0003 if om else 0
 coff_files=36+jg+8*folders;hl=16+len(member_name)+1
 data_start=coff_files+hl*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oj=[];kS=[];d8=0
 fQ=0;k0=0;decoded=[];ok=True;qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  d8+=data_bits;fQ+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oj.append((ei,m,"cab",data_mode,m,8*hl,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 total_blocks=sum(r["blocks"]for r in kS)
 ig=sum(r["stored"]for r in kS)
 total_bytes=data_start+ig+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jn:
  for row in kS:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bX=[r["blocks"]for r in kS]if jn else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if om else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else d8,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fQ}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());h3=0 if directory else d8
 if container_mode=="data_only":
  total=h3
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
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0]
 jl=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nK,folder_starts[0],total_blocks,gr,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pm(total_bytes)),tuple(pm(
  coff_files)),tuple(pm(folder_starts[0])),tuple(pl(
  total_blocks)),tuple(pl(gr)),tuple(pm(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(oj)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pm(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  ig,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,jl,jl,first["blocks"]),
  "trailer_hex":(tuple(pm(0)),tuple(pl(jl)),tuple(
  pl(jl))),"magic":et,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hl,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gr
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bX),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rC=(0x60,0xEA)
def pj(value):
 return int(value).to_bytes(2,"little")
def pk(value):
 return int(value).to_bytes(4,"little")
def pg(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pz(seq,method=0,nA=None,extended=False,d4=0
 ,file_comment=0,ob="primary",container_mode="primary",data_mode=
 "wlit",k9=None):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="x"
 elif ob=="long":
  member_name="a"*101
 elif ob=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 g4="identifiers.arj";directory=ob=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lZ={"volume":0x04,"chapter":0x08}.get(nA,0)
 file_flags=0x01 if nA=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if d4 else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(g4)+1+d4+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oj=[];kS=[];d8=0
 fQ=0;k0=0;decoded=[];ok=True;qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  d8+=data_bits;fQ+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oj.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 ig=sum(r["stored"]for r in kS)
 total_bytes=main_block+files*file_block+ig+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(g4),"main_name_nul":8
  ,"main_comment":8*d4,"main_comment_nul":8,"main_crc":32,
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
  directory else d8,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fQ,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());h3=0 if directory else d8
 if container_mode=="data_only":
  total=h3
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
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0];archive_blocks=files+2
 lX=(pj(0xEA60)+pj(30)+bytes([30,11,1,2,lZ,0,
  2,0])+pk(0)+pk(0)+pk(total_bytes)+pk(0)+
  pj(0)+pj(0)+bytes([0,0]))
 assert len(lX)==34
 main_crc=pg(lX+g4.encode()+b"\x00"+b"c"*
  d4+b"\x00")
 lj=(pj(0xEA60)+pj(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+pk(0)+pk(first["stored"])+
  pk(first["stored"])+pk(pg(first["payload"]))+pj
  (0)+pj(0x20)+pj(0))
 assert len(lj)==34
 file_crc=pg(lj+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lZ,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pg(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lX),tuple(g4.encode()),(0,),tuple(
  pk(main_crc)),tuple(lj),tuple(member_name.encode()),(0,),
  tuple(pk(file_crc)),tuple(pj(0xEA60)+pj(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(oj),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pk(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  ig,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lZ,file_flags),"trailer_hex":(
  tuple(pj(0xEA60)),tuple(pj(0)),tuple(pk(main_crc))),
  "magic":rC,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lZ,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
iu="-lh0-"
def pq(value):
 return int(value).to_bytes(2,"little")
def pr(value):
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
def fD(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qk(seq,method="-lh0-",level=1,fW=None,ob=
 "primary",container_mode="primary",data_mode="wlit",k9=None):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="x"
 elif ob=="long":
  member_name="a"*101
 elif ob=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=ob=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fD(fW)
 extra_n=1 if fW else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cL=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 kS=[];d8=0;fQ=0;k0=0;decoded=[];ok=True
 qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  d8+=data_bits;fQ+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oj.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 ig=sum(r["stored"]for r in kS)
 total_bytes=files*header_block+ig+1;sd=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sd*files,"os_id":8*sd*files,"extended_size":16*sd*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else d8,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fQ,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());h3=0 if directory else d8
 if container_mode=="data_only":
  total=h3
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
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0];archive_blocks=files+1
 crc16=kx(first["payload"])
 body=(method.encode()+pr(first["stored"])+pr(first["stored"]
  )+pr(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pq(crc16)+b"U"+pq(len(extended_data)))
 assert len(body)==cL;checksum=sum(body)%256
 mp=(pq(cL)if level==2 else bytes([
  cL]))
 header_bytes=(mp+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cL,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mp),(checksum,),tuple(method.encode()),tuple(
  pr(first["stored"])),tuple(member_name.encode()),tuple(pq(
  crc16)),(0x55,)if level else(),tuple(pq(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(oj),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ig,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pq(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
ip=2;io=0x1A
def pe(value):
 return int(value).to_bytes(2,"little")
def pf(value):
 return int(value).to_bytes(4,"little")
def kl(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def py(seq,method=2,ob="primary",container_mode="primary",
 data_mode="wlit",k9=None):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="x"
 elif ob=="long13":
  member_name="a"*13
 elif ob=="truncated":
  member_name=("a"*101)[:13]
 elif ob=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 li=member_name[:13];sD=13-len(li)
 directory=ob=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oj=[];kS=[];d8=0
 fQ=0;k0=0;decoded=[];ok=True;qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  d8+=data_bits;fQ+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oj.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 ig=sum(r["stored"]for r in kS)
 total_bytes=files*header_block+ig+2
 split={"marker":8*files,"method":8*files,"filename":8*len(li)*
  files,"nul_padding":8*sD*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else d8,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fQ,
  "end_marker":16}
 total=sum(split.values());h3=0 if directory else d8
 if container_mode=="data_only":
  total=h3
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
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0];archive_blocks=files+1
 crc16=kl(first["payload"]);field=li.encode()+bytes(sD)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pf(first["stored"])+
  pe(0x0021)+pe(0)+pe(crc16)+pf(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,li,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(li),sD,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pf(first["stored"
  ])),tuple(pe(0x0021)),tuple(pe(crc16)),tuple(pf(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(oj),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ig,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sD,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(pe(crc16))),"magic":(
  0x1A,method),"namesize":len(li),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(li),sD),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
iw=0;pa=0xFDC4A7DC
def pv(value):
 return int(value).to_bytes(2,"little")
def pw(value):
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
def kG(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rA(seq,method=0,ob="primary",container_mode="primary",
 data_mode="wlit",k9=None,d4=0,fU=0,
 tg=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="x"
 elif ob=="long13":
  member_name="a"*13
 elif ob=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 li=member_name[:13];sD=13-len(li);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if d4 else 0)+(1 if fU else 0)+(1 if
  tg else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oj=[];kS=[];d8=0
 fQ=0;k0=0;decoded=[];ok=True;qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  d8+=data_bits;fQ+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oj.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 ig=sum(r["stored"]for r in kS)
 jg=d4+files*(fU+tg)
 total_bytes=archive_block_bytes+d4+files*header_block+jg\
  -d4+ig
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(li)*files,
  "nul_padding":8*sD*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jg,"data_bits":0 if directory else d8,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fQ}
 total=sum(split.values());h3=0 if directory else d8
 g3=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 k8=tuple(k for k in split if k not in g3 and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=h3
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in g3)
  for k in g3:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in k8)
  for k in k8:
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
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0];archive_blocks=files+1
 crc16=kF(first["payload"]);field=li.encode()+bytes(sD)
 assert len(field)==13;first_offset=archive_block_bytes+d4;offsets=[]
 pos=first_offset
 for r in kS:
  offsets.append(pos);pos+=header_block+tg+fU+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kF(first["payload"])
 crc32=kG(first["payload"])
 bU=archive_block_bytes if d4 else 0
 cG=(offsets[0]+header_block+tg if fU else
  0)
 next_offset=offsets[1]if files>1 else 0
 fP=(pw(pa)+pw(first_offset)+pw(0)+
  bytes([2,10])+pw(bU)+pv(d4)+
  bytes(12)+bytes(2))
 assert len(fP)==34
 jc=(pw(pa)+pw(next_offset)+pw(offsets[0
  ])+pv(0x0021)+pv(0)+pv(crc16)+pw(first["stored"
  ])+pw(first["stored"])+bytes([2,10,deleted,0])+pw(
  cG)+pv(fU)+field+bytes([tg,0])+
  pw(crc32)+bytes(1))
 assert len(jc)==header_block;header_bytes=fP+jc
 checksum=crc16
 header_vals=(pa,first_offset,0,2,10,bU,
  d4,12,pa,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cG,
  fU,li,tg,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(li),sD,13,method)
 header_hex=(tuple(pw(pa)),tuple(pw(first_offset)),
  tuple(pw(0)),(2,),(10,),tuple(pw(bU)),
  tuple(pv(d4)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pw(pa)),tuple(pw(next_offset)),tuple(pw(
  offsets[0])),tuple(pv(0x0021)),tuple(pv(0)),tuple(pv(
  crc16)),tuple(pw(first["stored"])),tuple(pw(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pw(cG)),tuple(
  pv(fU)),tuple(field),(tg,),(0,),tuple(pw(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(oj),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ig,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sD,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pv(crc16))),"magic":(
  pa,),"namesize":len(li),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(li),sD),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
ke=b"PACK"
def pt(value):
 return int(value).to_bytes(4,"little")
def qR(seq,ob="primary",container_mode="primary",data_mode=
 "wlit",k9=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="x"
 elif ob=="long56":
  member_name="a"*56
 elif ob=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 li=member_name[:56];sD=56-len(li);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 kS=[];d8=0;fQ=0;k0=0;decoded=[];ok=True
 qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  d8+=data_bits;fQ+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oj.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 ig=sum(r["stored"]for r in kS);jg=0
 total_bytes=archive_block_bytes+ig+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(li)*files,"nul_padding":8*sD*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  d8,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fQ}
 total=sum(split.values());h3=d8
 g3=("magic","directory_offset","directory_length")
 k8=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=h3
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in g3)
  for k in g3:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k8)
  for k in k8:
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
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0];archive_blocks=files+1
 field=li.encode()+bytes(sD);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kS:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kS:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fP=(ke+pt(dir_offset)+pt(dir_length))
 assert len(fP)==12
 jc=(field+pt(offsets[0])+pt(first["stored"]))
 assert len(jc)==header_block;header_bytes=fP+jc
 header_vals=("PACK",dir_offset,dir_length,li,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  li),sD,56,0,layout,data_mode)
 header_hex=(tuple(ke),tuple(pt(dir_offset)),tuple(pt
  (dir_length)),tuple(field),tuple(pt(offsets[0])),tuple(pt(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(oj),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ig,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sD,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  li),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(li),sD),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
kg=b"PWAD"
def pu(value):
 return int(value).to_bytes(4,"little")
def ru(seq,ob="primary",lW="primary",container_mode=
 "primary",data_mode="wlit",k9=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="X"
 elif ob=="lower":
  member_name="identifi"
 elif ob=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 li=member_name[:8];sD=8-len(li)
 magic=b"IWAD"if lW=="iwad"else kg;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 kS=[];d8=0;fQ=0;k0=0;decoded=[];ok=True
 qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  d8+=data_bits;fQ+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oj.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 ig=sum(r["stored"]for r in kS);jg=0
 total_bytes=archive_block_bytes+ig+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(li)*files,"nul_padding":8*
  sD*files,"extra_entry":0,"data_bits":d8,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fQ}
 total=sum(split.values());h3=d8
 g3=("magic","numlumps","infotableofs")
 k8=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=h3
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in g3)
  for k in g3:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k8)
  for k in k8:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0];archive_blocks=files+1
 field=li.encode()+bytes(sD);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kS:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kS:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fP=(magic+pu(files)+pu(dir_offset))
 assert len(fP)==12
 jc=(pu(offsets[0])+pu(first["stored"])+field)
 assert len(jc)==header_block;header_bytes=fP+jc
 header_vals=(magic.decode(),files,dir_offset,li,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  li),sD,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pu(files)),tuple(pu(
  dir_offset)),tuple(pu(offsets[0])),tuple(pu(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(oj),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ig,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sD,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(li),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  li),sD),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ev=b"KenSilverman"
def pn(value):
 return int(value).to_bytes(4,"little")
def p7(seq,ob="primary",rg="primary",container_mode=
 "primary",data_mode="wlit",k9=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="X.DAT"
 elif ob=="lower":
  member_name="identifi.dat"
 elif ob=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 li=member_name[:12];sD=12-len(li)
 signature=b"kensilverman"if rg=="lower_sig"else ev;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 kS=[];d8=0;fQ=0;k0=0;decoded=[];ok=True
 qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  d8+=data_bits;fQ+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oj.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 ig=sum(r["stored"]for r in kS);jg=0
 total_bytes=archive_block_bytes+ig+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(li)*files
  ,"nul_padding":8*sD*files,"size":32*files,"extra_entry":0,
  "data_bits":d8,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fQ}
 total=sum(split.values());h3=d8
 g3=("signature","numfiles");k8=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=h3
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in g3)
  for k in g3:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k8)
  for k in k8:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0];archive_blocks=files+1
 field=li.encode()+bytes(sD);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in kS:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in kS:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fP=(signature+pn(files));assert len(fP)==16
 jc=(field+pn(first["stored"]));assert len(jc)==header_block
 header_bytes=fP+jc
 header_vals=(signature.decode(),files,dir_offset,li,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  li),sD,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pn(files)),tuple(pn(
  dir_offset)),tuple(field),tuple(pn(first["stored"])),tuple(
  pn(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(oj),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ig,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sD,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(li),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  li),sD),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ex=b"DHF"
def po(value):
 return int(value).to_bytes(4,"little")
def qa(seq,ob="primary",rg="primary",container_mode=
 "primary",data_mode="wlit",k9=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 size=k9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ob=="short":
  member_name="X.DAT"
 elif ob=="lower":
  member_name="identifiers.d"
 elif ob=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 li=member_name[:13];sD=13-len(li)
 signature=b"dhf"if rg=="lower_sig"else ex;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oj=[]
 kS=[];d8=0;fQ=0;k0=0;decoded=[];ok=True
 qT=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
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
  kS.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  d8+=data_bits;fQ+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oj.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
   elements.append((len(elements)+1,ei,"literal",qT+t+1,1,(x,index[
    x]),charge,k0))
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
  qT+=m
 ig=sum(r["stored"]for r in kS);jg=0
 total_bytes=archive_block_bytes+ig+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(li)*files
  ,"nul_padding":8*sD*files,"size":32*files,"extra_entry":0,
  "data_bits":d8,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fQ}
 total=sum(split.values());h3=d8
 g3=("signature","numfiles");k8=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=h3
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in g3)
  for k in g3:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k8)
  for k in k8:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-h3
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kS[0];archive_blocks=files+1
 field=li.encode()+bytes(sD);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in kS:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in kS:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fP=(signature+po(files));assert len(fP)==7
 jc=(field+po(first["stored"]));assert len(jc)==header_block
 header_bytes=fP+jc
 header_vals=(signature.decode(),files,dir_offset,li,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  li),sD,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(po(files)),tuple(po(
  dir_offset)),tuple(field),tuple(po(first["stored"])),tuple(
  po(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  h3,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(oj),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ig,"packed_bytes":ig,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d8,"rep_bits":
  fQ,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ig,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sD,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(li),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  li),sD),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
it=b"(This file must be converted with BinHex 4.0)"
fu=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fu)==64;assert len(it)==45
def kq(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dL(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gJ(data):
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
def kr(data,q9):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif q9 and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qb(seq,iM="primary",line_mode="lf",wrap=64,ob=
 "primary",oM="primary",gj="empty",q8="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if ob=="short":
  member_name="X.DAT"
 elif ob=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oL="BINA"if oM=="bina_muse"else"TEXT"
 rS="MUSE"if oM=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 q2=payload if gj=="copy"else b"";name_bytes=member_name.encode()
 lC=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oL.
  encode()+rS.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(q2).to_bytes(4,"big"))
 ly=kq(lC);pQ=kq(payload)
 h7=kq(q2);header=lC+ly.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pQ.to_bytes(2,"big")+q2+h7.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=lC+payload+q2
 else:
  binary=(header+payload+pQ.to_bytes(2,"big")+q2+h7
   .to_bytes(2,"big"))
 hf=len(binary)
 if q8=="run":
  rle,escaped=gJ(binary)
 else:
  rle,escaped=dL(binary)
 ow=len(rle);encoded_chars=(8*ow+5)//6
 qQ=encoded_chars*6-8*ow
 acc=int.from_bytes(rle,"big")<<qQ if ow else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fu[(acc>>shift)&63])
 r3="".join(chars).encode();assert len(r3)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[r3[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lK=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=it
 if iM in("no_banner","banner_excluded"):
  iN=b"";iL=0;e1=0
 elif iM=="banner_no_lf":
  iN=banner;iL=8*len(banner);e1=0
 else:
  iN=banner+eol;iL=8*len(banner);e1=8*len(eol)
 if iM=="colons_lfs_excluded":
  text=banner+r3
  split={"banner":iL,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(iN+b":"+body+b":"+eol)
  split={"banner":iL,"banner_lf":e1,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lK,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if iM not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if iM=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif iM=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if iM!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=r3:
   ok=False
  rev={c:i for i,c in enumerate(fu)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qQ and value&((1<<qQ)-1):
   ok=False
  q7=(value>>qQ).to_bytes(ow,"big")if ow else b""
  if q7!=rle:
   ok=False
  iX=kr(q7,q8=="run")
  if iX!=binary:
   ok=False
  if container_mode=="no_header":
   fork=iX[:data_bytes]if iX else b""
   rest=iX[data_bytes:]if iX else b""
   if len(rest)!=4+len(q2):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pQ:
    ok=False
   elif rest[2:2+len(q2)]!=q2:
    ok=False
   elif int.from_bytes(rest[2+len(q2):],"big")!=h7:
    ok=False
  elif container_mode=="no_crcs":
   fork=iX[len(lC):len(lC)+data_bytes]if iX else b""
   if iX[:len(lC)]!=lC:
    ok=False
  else:
   if iX[:len(header)]!=header:
    ok=False
   fork=iX[len(header):len(header)+data_bytes]if iX else b""
   tail=iX[len(header)+data_bytes:]if iX else b""
   if len(tail)!=4+len(q2):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pQ:
    ok=False
   elif tail[2:2+len(q2)]!=q2:
    ok=False
   elif int.from_bytes(tail[2+len(q2):],"big")!=h7:
    ok=False
   if kq(lC)!=ly:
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
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(it.decode(),member_name,0,oL,rS,0,
  data_bytes,len(q2),ly,pQ,h7,hf,
  ow,escaped,encoded_chars,lK,qQ,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oL.encode()),tuple(rS.
  encode()),tuple(ly.to_bytes(2,"big")),tuple(pQ.to_bytes(2
  ,"big")),tuple(h7.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(q2)),("encoded_chars",encoded_chars),("lines"
  ,lK))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":oj,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ow,"packed_bytes":ow,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":jv,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":hf,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":hf,"archive_pad_bytes":qQ,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(ly,pQ,
  h7,escaped),"trailer_hex":(tuple(ly.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(it.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lK,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":r3}
def cB(data,oX):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oX=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cA(chars,oX):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oX=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rt(seq,ol="644",ob="primary",line_mode="lf",
 oX="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if ob=="short":
  member_name="X.DAT"
 elif ob=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=ol;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jx=f"begin {perm} {member_name}";jw=jx.encode()+eol
 oW=b"`"if oX=="backtick"else b" ";zero_line=oW+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 l8=len(chunks);fT=[];nC=0;space_count=0;k2=[]
 for chunk in chunks:
  enc,pad,spaces=cB(chunk,oX);nC+=pad
  space_count+=spaces;fT.append(enc)
  if container_mode=="length_excluded":
   k2.append(enc)
  else:
   k2.append(bytes([32+len(chunk)])+enc)
 r3=b"".join(fT);encoded_chars=len(r3)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qG=container_mode in("no_header_end","header_end_excluded")
 lu=b""if qG else jw;lv=b""if qG else end_line
 body=b"".join(line+eol for line in k2)
 text=lu+body+zero_line+lv
 split={"header":0 if qG else 8*len(jx),"header_lf":0 if
  qG else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*l8,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*l8,"zero_line":8*len(zero_line),
  "end_line":0 if qG else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  h0=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oW:
    length=raw[0]-32;r1=4*((length+2)//3)
    kQ=cA(raw[1:1+r1],oX)
    if kQ is None or length<1:
     ok=False
     break
    parts.append(kQ[:length]);raw=raw[1+r1:]
   if raw!=oW:
    ok=False
   h0=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oW:
    ok=False;d7=lines
   else:
    d7=lines[:-1]
   if len(d7)!=l8:
    ok=False
   parts=[]
   for line in d7:
    if container_mode=="length_excluded":
     kQ=cA(line,oX)
     if kQ is None:
      ok=False;kQ=b""
     parts.append(kQ)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kQ=cA(line[1:],oX)
     if kQ is None:
      ok=False;kQ=b""
     parts.append(kQ[:length])
   h0=b"".join(parts)
   if container_mode=="length_excluded":
    h0=h0[:data_bytes]
  if h0!=payload:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"uue",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,int(perm),oX,chunk_size,
  data_bytes,l8,len(jw),encoded_chars,nC,byte_pad
  ,len(text),l8,l8,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jx.encode()),tuple(oW),tuple(b"end"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("chunks",
  l8),("encoded_chars",encoded_chars),("length_chars",l8)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oj,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nC,"archive_pad_bytes":nC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(l8,encoded_chars,nC,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"crc32":0,
  "archive_block_bytes":len(jw)+len(zero_line)+len(end_line),
  "dir_offset":len(jw),"dir_length":l8,"offsets":(len(
  jw),),"header_bytes":jw,"uue_text":text,"uue_data":
  payload,"uue_encoded":r3}
gx=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cD(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];j8=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    j8+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gx[group])
 return bytes(out),pad,j8
def cC(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gx:
    group=gx.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rw(seq,ol="644",ob="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if ob=="short":
  member_name="X.DAT"
 elif ob=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=ol;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jx=f"begin {perm} {member_name}";jw=jx.encode()+eol
 oW=b" "if alphabet_mode=="uue"else b"+";zero_line=oW+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 l8=len(chunks);fT=[];nC=0;zero_count=0;k2=[]
 for chunk in chunks:
  enc,pad,zeros=cD(chunk,alphabet_mode);nC+=pad
  zero_count+=zeros;fT.append(enc)
  if container_mode=="length_excluded":
   k2.append(enc)
  else:
   if alphabet_mode=="uue":
    jB=bytes([32+len(chunk)])
   else:
    jB=gx[len(chunk):len(chunk)+1]
   k2.append(jB+enc)
 r3=b"".join(fT);encoded_chars=len(r3)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qG=container_mode in("no_header_end","header_end_excluded")
 lu=b""if qG else jw;lv=b""if qG else end_line
 body=b"".join(line+eol for line in k2)
 text=lu+body+zero_line+lv
 split={"header":0 if qG else 8*len(jx),"header_lf":0 if
  qG else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*l8,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*l8,"zero_line":8*len(zero_line),
  "end_line":0 if qG else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  h0=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oW:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gx:
     length=gx.index(raw[0])
    else:
     length= -1
    r1=4*((length+2)//3)
    kQ=cC(raw[1:1+r1],alphabet_mode)
    if kQ is None or length<1:
     ok=False
     break
    parts.append(kQ[:length]);raw=raw[1+r1:]
   if raw!=oW:
    ok=False
   h0=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oW:
    ok=False;d7=lines
   else:
    d7=lines[:-1]
   if len(d7)!=l8:
    ok=False
   parts=[]
   for line in d7:
    if container_mode=="length_excluded":
     kQ=cC(line,alphabet_mode)
     if kQ is None:
      ok=False;kQ=b""
     parts.append(kQ)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gx:
      length=gx.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kQ=cC(line[1:],alphabet_mode)
     if kQ is None:
      ok=False;kQ=b""
     parts.append(kQ[:length])
   h0=b"".join(parts)
   if container_mode=="length_excluded":
    h0=h0[:data_bytes]
  if h0!=payload:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"xxe",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,l8,len(jw),encoded_chars,nC,byte_pad
  ,len(text),l8,l8,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jx.encode()),tuple(oW),tuple(b"end"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("chunks",
  l8),("encoded_chars",encoded_chars),("length_chars",l8)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oj,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nC,"archive_pad_bytes":nC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(l8,encoded_chars,nC,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"crc32":0,
  "archive_block_bytes":len(jw)+len(zero_line)+len(end_line),
  "dir_offset":len(jw),"dir_length":l8,"offsets":(len(
  jw),),"header_bytes":jw,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":r3,"xxe_alphabet":gx}
def g2(payload,line_size,je,container_mode):
 pM={0,10,13,61}
 if je=="tab":
  pM=pM|{9}
 emitted=bytearray();oO=0;r7=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pA=len(emitted)%line_size==0
  lL=(pA and c in(32,46)and je!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);oO+=1
  elif c in pM or lL:
   emitted.append(61);emitted.append((c+64)%256);r7+=1
   if lL and c not in pM:
    line_start_escapes+=1
  else:
   emitted.append(c);oO+=1
 return(bytes(emitted),oO,r7,line_start_escapes)
def bG(emitted,container_mode):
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
def oU(seq,line_size=128,ob="primary",line_mode="crlf",
 je="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gS(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,m5(v))if v else 0
 if ob=="short":
  member_name="X.DAT"
 elif ob=="lower":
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
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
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
  jx=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jx=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jp=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jp+=f" pcrc32={crc32:08x}"
 jw=jx.encode()+eol;jo=jp.encode()+eol
 emitted,oO,r7,line_start_escapes=g2(payload,
  line_size,je,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"unescaped_bytes":8*oO,
  "escape_introducers":8*(r7-line_start_escapes),"escaped_bytes":8*(
  r7-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*od,"footer":0 if qG else 8
  *len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   if f"size={data_bytes}"not in jx:
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   if f"crc32={crc32:08x}"not in jp:
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;ot=len(emitted)
   while ot>0:
    take=min(line_size,ot);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);ot-=take
   if pos!=len(raw):
    ok=False
   hA=b"".join(parts)
  elif not eol:
   hA=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hA=b"".join(rows)
  if hA!=emitted:
   ok=False
  h0=bG(hA,container_mode)
  if h0 is None:
   ok=False;h0=b""
  if h0!=payload:
   ok=False
  if binascii.crc32(h0)&0xFFFFFFFF!=crc32:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"yenc",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,je,line_size,
  data_bytes,od,len(jw),len(emitted),r7,byte_pad,len
  (text),oO,od,len(emitted),len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("emitted_bytes",len(emitted)),("escape_count",r7),(
  "text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*r7,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+r7,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+r7,"archive_pad_bytes":r7,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(emitted),r7,
  line_start_escapes),"trailer_hex":(tuple(jo),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jw),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jw),
  "main_block":len(jw),"file_block":len(jw),"crc32":
  crc32,"archive_block_bytes":len(jw)+len(jo),
  "dir_offset":len(jw),"dir_length":od,"offsets":(len(
  jw),),"header_bytes":jw,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
o7=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
o8=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def eH(payload,alphabet_mode,hZ,container_mode):
 alphabet=o8 if alphabet_mode=="urlsafe"else o7;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 k1=len(chars);md=(-k1)%4
 if hZ=="none"or container_mode=="padding_excluded":
  og=0
 else:
  og=md
 r3=("".join(chars)+"="*og).encode()
 return r3,k1,og
def bk(r3,alphabet_mode):
 alphabet=o8 if alphabet_mode=="urlsafe"else o7
 try:
  text=r3.decode("ascii")
 except Exception:
  return None
 ri=text.rstrip("=");og=len(text)-len(ri)
 if og>2 or"="in ri:
  return None
 if og and len(text)%4:
  return None
 if len(ri)%4==1:
  return None
 if any(c not in alphabet for c in ri):
  return None
 padded=ri+"="*((-len(ri))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iT(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,og=eH(payload,alphabet_mode,
  hZ,container_mode)
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"encoded_data_chars":8*k1,
  "padding_chars":8*og,"encoded_line_crlfs":8*len(eol)*od,
  "footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=bk(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"base64",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,len(r3),len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("padding_count",og),(
  "text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"base64_text":text,"base64_data":payload,"base64_encoded":
  r3}
o5=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
o3=("0123456789ABCDEFGHIJKLMNOPQRSTUV");mL={0:0,1:2,2:4,3:5,4:7,5:8}
o4={0:0,2:6,4:4,5:3,7:1}
def eD(payload,alphabet_mode,hZ,container_mode):
 alphabet=o3 if alphabet_mode=="hex"else o5;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mL[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 k1=len(chars);md=(-k1)%8
 if hZ=="none"or container_mode=="padding_excluded":
  og=0
 else:
  og=md
 r3=("".join(chars)+"="*og).encode()
 return r3,k1,og
def bf(r3,alphabet_mode):
 alphabet=o3 if alphabet_mode=="hex"else o5
 try:
  text=r3.decode("ascii").upper()
 except Exception:
  return None
 ri=text.rstrip("=");og=len(text)-len(ri)
 if"="in ri:
  return None
 rem=len(ri)%8
 if rem not in o4:
  return None
 if og and(len(text)%8 or og!=o4[rem]):
  return None
 if any(c not in alphabet for c in ri):
  return None
 padded=ri+"="*((-len(ri))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iP(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,og=eD(payload,alphabet_mode,
  hZ,container_mode)
 if label_mode=="lower_encoded":
  r3=r3.lower()
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"encoded_data_chars":8*k1,
  "padding_chars":8*og,"encoded_line_crlfs":8*len(eol)*od,
  "footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=bf(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"base32",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,len(r3),len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("padding_count",og),(
  "text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"base32_text":text,"base32_data":payload,"base32_encoded":
  r3}
_B16="0123456789ABCDEF";ka="0123456789abcdef"
def eC(payload,alphabet_mode,hZ,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  r3="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  r3=" ".join(pairs)
 elif alphabet_mode=="colon":
  r3=":".join(pairs)
 elif alphabet_mode=="0x":
  r3="".join("0x"+p for p in pairs)
 else:
  r3="".join(pairs)
 raw=r3.encode()
 return raw,len(raw),0
def be(r3,alphabet_mode):
 try:
  text=r3.decode("ascii")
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
 alphabet=ka if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def iO(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,og=eC(payload,alphabet_mode,
  hZ,container_mode)
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"encoded_data_chars":8*k1,
  "padding_chars":8*og,"encoded_line_crlfs":8*len(eol)*od,
  "footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=be(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"base16",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,len(r3),len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("padding_count",og),(
  "text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"base16_text":text,"base16_data":payload,"base16_encoded":
  r3}
def eJ(payload,alphabet_mode):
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
def eI(payload,alphabet_mode,hZ,container_mode):
 groups=eJ(payload,alphabet_mode)
 if alphabet_mode=="space":
  r3=b" ".join(groups)
 else:
  r3=b"".join(groups)
 return r3,len(r3),0
def bl(r3,alphabet_mode):
 try:
  text=r3.decode("ascii")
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
   if eJ(raw,"primary")[0].decode()!=group:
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
def iU(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jx="<~";jp="~>"
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,og=eI(payload,alphabet_mode,
  hZ,container_mode)
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"encoded_data_chars":8*k1,
  "padding_chars":8*og,"encoded_line_crlfs":8*len(eol)*od,
  "footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=bl(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"base85",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,len(r3),len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("padding_count",og),(
  "text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"base85_text":text,"base85_data":payload,"base85_encoded":
  r3}
o6=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
iq=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
ir=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cY(alphabet_mode):
 if alphabet_mode=="flickr":
  return iq
 if alphabet_mode=="ripple":
  return ir
 return o6
def eF(payload,alphabet_mode,hZ,container_mode):
 alpha=cY(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 j0="".join(reversed(digits));r3=alpha[0]*zeros+j0
 if alphabet_mode=="space":
  groups=[r3[i:i+8]for i in range(0,len(r3),8)];r3=" ".join(groups)
 raw=r3.encode()
 return raw,len(raw)-zeros,zeros
def bh(r3,alphabet_mode):
 try:
  text=r3.decode("ascii")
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
 alpha=cY(alphabet_mode)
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
def iR(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,og=eF(payload,alphabet_mode,
  hZ,container_mode)
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"encoded_data_chars":8*k1,
  "padding_chars":8*og,"encoded_line_crlfs":8*len(eol)*od,
  "footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=bh(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"base58",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,len(r3),len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("padding_count",og),(
  "text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"base58_text":text,"base58_data":payload,"base58_encoded":
  r3}
gz=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
kd=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kc=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cZ(alphabet_mode):
 if alphabet_mode=="upper":
  return kd
 if alphabet_mode=="lower":
  return kc
 return gz
def eG(payload,alphabet_mode,hZ,container_mode):
 alpha=cZ(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 j0="".join(reversed(digits));r3=alpha[0]*zeros+j0
 if alphabet_mode=="space":
  groups=[r3[i:i+8]for i in range(0,len(r3),8)];r3=" ".join(groups)
 raw=r3.encode()
 return raw,len(raw)-zeros,zeros
def bj(r3,alphabet_mode):
 try:
  text=r3.decode("ascii")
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
 alpha=cZ(alphabet_mode)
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
def iS(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,og=eG(payload,alphabet_mode,
  hZ,container_mode)
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"encoded_data_chars":8*k1,
  "padding_chars":8*og,"encoded_line_crlfs":8*len(eol)*od,
  "footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=bj(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"base62",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,len(r3),len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("padding_count",og),(
  "text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"base62_text":text,"base62_data":payload,"base62_encoded":
  r3}
kb=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def eE(payload,alphabet_mode,hZ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kb[d]for d in digits);i+=2
 lw=len(chars);ib=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kb[d]for d in digits);ib=2
 r3="".join(chars)
 if alphabet_mode=="space":
  groups=[r3[j:j+8]for j in range(0,len(r3),8)];r3=" ".join(groups)
  if groups:
   lw+=len(groups)-1
 raw=r3.encode()
 return raw,lw,ib
def bg(r3,alphabet_mode):
 try:
  text=r3.decode("ascii")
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
 if any(c not in kb for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[kb.index(c)for c in text];raw=bytearray()
 p6=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,p6,3):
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
def iQ(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,og=eE(payload,alphabet_mode,
  hZ,container_mode)
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"full_pair_chars":8*k1,
  "final_single_byte_chars":8*og,"encoded_line_crlfs":8*len(eol)*
  od,"footer":0 if qG else 8*len(jp),"footer_crlf":
  0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=bg(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"base45",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,r3.count(b" "),len(jo),len
  (jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("final_single_byte_chars",
  og),("space_chars",r3.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"base45_text":text,"space_chars":r3.count(b" "),
  "base45_data":payload,"base45_encoded":r3}
kh=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def iI(payload,alphabet_mode,hZ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 og=(-len(data))%4;padded=data+bytes(og);chars=[]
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
  chars.extend(kh[d]for d in digits)
 r3="".join(chars)
 if alphabet_mode=="space":
  groups=[r3[j:j+8]for j in range(0,len(r3),8)];r3=" ".join(groups)
 raw=r3.encode()
 return raw,len(raw),og
def bT(r3,alphabet_mode):
 try:
  text=r3.decode("ascii")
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
 if any(c not in kh for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[kh.index(c)for c in text];raw=bytearray()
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
def ry(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,og=iI(payload,alphabet_mode,
  hZ,container_mode)
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"encoded_chars":8*k1,
  "encoded_line_crlfs":8*len(eol)*od,"footer":0 if qG else 8
  *len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=bT(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)<la:
   ok=False
  if any(h0[la:]):
   ok=False
  h0=h0[:la]
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"z85",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,r3.count(b" "),len(jo),len
  (jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("zero_pad_bytes",og),
  ("space_chars",r3.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"z85_text":text,"space_chars":r3.count(b" "),
  "z85_data":payload,"z85_encoded":r3}
fr=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fv(mode):
 if mode=="rev_alpha":
  return fr[::-1]
 return fr
def b1(data,mode):
 alpha=fv(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eK(payload,alphabet_mode,hZ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 r3,stats=b1(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[r3[j:j+8]for j in range(0,len(r3),8)];r3=" ".join(groups)
 raw=r3.encode()
 return raw,len(raw),stats
def bm(r3,alphabet_mode):
 try:
  text=r3.decode("ascii")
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
 alpha=fv(alphabet_mode)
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
 back=bytes(raw);again,_stats=b1(back,alphabet_mode)
 if again!=text:
  return None
 return back
def iV(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats=eK(payload,alphabet_mode,
  hZ,container_mode)
 (rL,rM,pair_count,final_n,final_b,og)=stats
 if line_size:
  lines=[r3[i:i+line_size]for i in range(0,len(r3),line_size)]
 else:
  lines=[r3]if r3 else[]
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=b"".join(line+eol for line in lines)
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"encoded_chars":8*k1,
  "encoded_line_crlfs":8*len(eol)*od,"footer":0 if qG else 8
  *len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  if not eol:
   hB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=od:
    ok=False
   hB=b"".join(rows)
  if hB!=r3:
   ok=False
  h0=bm(hB,alphabet_mode)
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"base91",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),len(r3),og,byte_pad,
  len(text),k1,od,r3.count(b" "),len(jo),len
  (jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",len(r3)),("final_flush_chars",
  og),("space_chars",r3.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rL),("chunk14_count",rM),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,len(r3),og,k1)
  ,"trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"base91_text":text,"space_chars":r3.count(b" "),
  "base91_data":payload,"base91_encoded":r3}
def iE(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=iE(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mR(data,i,cur,limit,mode):
 b=data[i];ln=iE(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def eT(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mR(data,i,len(cur),limit,mode)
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
def kA(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eT(data,alphabet_mode,line_size,eol)
def dP(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nQ):
   return None
  pJ=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rQ=row[:-1]
   else:
    rQ=row
   if rQ[-1:]in(b" ",b"\t"):
    return None
   pJ.append(rQ)
 else:
  pJ=[];pos=0
  for j,ln in enumerate(nQ):
   rQ=body[pos:pos+ln]
   if len(rQ)!=ln:
    return None
   pos+=ln
   if j<len(nQ)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rQ[-1:]in(b" ",b"\t"):
    return None
   pJ.append(rQ)
  if pos!=len(body):
   return None
 if[len(c)for c in pJ]!=nQ:
  return None
 text=b"".join(pJ)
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
 back=bytes(out);again,_c,_s,_l=eT(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sN(seq,line_size=76,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=kA(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"literal_chars":8*nS,"escaped_triplets"
  :24*nw,"literal_space_tab":8*jD,"escaped_space_tab":24*
  jf,"soft_breaks":8*og,"soft_break_crlfs":8*len(eol)*
  og,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qG
  else 8*len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=dP(hB,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"qp",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("soft_breaks",og),(
  "literal_space_tab",jD),("text_bytes",len(text)),(
  "literal_count",nS),("escaped_count",nw),(
  "escaped_space_tab",jf),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"qp_text":text,"space_chars":jD,"qp_data":payload,
  "qp_encoded":r3}
kf=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
o9=set(b"!$&'()*+,;=")
def gN(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in kf:
  return True
 if mode=="subdelims"and byte in o9:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kz(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gN(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dO(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kz(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 og=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],og,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def iD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dO(data,alphabet_mode,line_size,eol)
def da(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nQ):
   return None
  pJ=rows
 else:
  pJ=[];pos=0
  for ln in nQ:
   rQ=body[pos:pos+ln]
   if len(rQ)!=ln:
    return None
   pos+=ln;pJ.append(rQ)
  if pos!=len(body):
   return None
 if[len(c)for c in pJ]!=nQ:
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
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
  elif gN(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qS(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=iD(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"literal_chars":8*nS,"percent_triplets"
  :24*nw,"line_crlfs":8*len(eol)*og,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qG else 8*len(jp),
  "footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=da(hB,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1)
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"pct",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "space_count",jD),("text_bytes",len(text)),("literal_count",
  nS),("escaped_count",nw),("plus_count",jf),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"pct_text":text,"space_chars":jD,"pct_data":
  payload,"pct_encoded":r3}
def gQ(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gP(data,mode):
 offset=gQ(mode)
 return"".join(chr(offset+byte)for byte in data)
def eS(data,mode):
 mapped=gP(data,mode)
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
def db(data,mode,line_size,eol):
 raw=eS(data,mode);mapped=gP(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qI=len(mapped)-basic
 sf=raw.count(b"-");hD=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qI,sf,hD,og,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return db(data,alphabet_mode,line_size,eol)
def ct(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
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
 offset=gQ(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=db(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def on(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=gO(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"punycode_body_chars":8*(k1-
  jD),"delimiter_hyphens":8*jD,"line_crlfs":8*len(eol)*
  og,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qG
  else 8*len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=ct(hB,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"puny",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "delimiter_hyphens",jD),("text_bytes",len(text)),(
  "basic_count",nS),("nonbasic_count",nw),(
  "first_hyphen_pos",jf),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"puny_text":text,"hyphen_chars":jD,"puny_data":
  payload,"puny_encoded":r3}
def g1(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def g0(data,mode):
 offset=g1(mode)
 return"".join(chr(offset+byte)for byte in data)
rD=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gX(ch,mode):
 if mode=="optional":
  return ch in rD
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gZ(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rD:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rD and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def eY(data,mode):
 mapped=g0(data,mode)
 if mode=="optional":
  return gZ(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kE(raw,mode):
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
def di(data,mode,line_size,eol):
 raw=eY(data,mode);mapped=g0(data,mode)
 direct=sum(1 for ch in mapped if gX(ch,mode));s3=len(mapped)-direct
 starts,terms=kE(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,s3,len(starts),starts[0]if starts else-1,og,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return di(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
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
 offset=g1(mode);out=bytearray()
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
def oP(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=gY(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"utf7_body_chars":8*(k1-jD-
  mt),"shift_starts":8*jD,"shift_terminators":8*
  mt,"line_crlfs":8*len(eol)*og,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qG else 8*len(jp),
  "footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=cz(hB,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"utf7",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "shift_starts",jD),("text_bytes",len(text)),("direct_count",
  nS),("shifted_count",nw),("first_shift_pos",jf),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mt),("shift_start_positions",oD),(
  "shift_terminator_positions",rn))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"utf7_text":text,"shift_chars":jD,"utf7_data":
  payload,"utf7_encoded":r3}
def gW(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gV(byte,mode):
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
def eX(data,mode):
 return"".join(gV(byte,mode)for byte in data).encode("ascii")
def kD(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nG=0;i=0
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
    nG+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 mX=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-mX-u_count-nG
 return(mX,u_count,esc,first,nG,tuple(dist),other)
def dh(data,mode,line_size,eol):
 raw=eX(data,mode)
 (mX,u_count,esc,first,nG,dist,other)=kD(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mX,u_count,esc,first,og,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nG,
  dist,other)
 return body,encoded_chars,stats,lines
def gU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dh(data,alphabet_mode,line_size,eol)
def cy(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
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
 back=bytes(out);again,_c,_s,_l=dh(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oN(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=gU(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"backslash_chars":8*nS,"u_chars":8*
  nw,"hex_digit_chars":8*mt,"other_body_chars":8*rn,
  "line_crlfs":8*len(eol)*og,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=cy(hB,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"uesc",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("backslash_count"
  ,nS),("u_count",nw),("first_escape_pos",jf),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mt),("hex_digit_distribution",oD),(
  "other_body_chars",rn))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"uesc_text":text,"escape_chars":jD,"uesc_data":
  payload,"uesc_encoded":r3}
def gH(byte,mode):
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
def eP(data,mode):
 return"".join(gH(byte,mode)for byte in data).encode("ascii")
def fB(mode):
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
def kp(raw,mode):
 dist=[0]*16;ent=0;first= -1;nG=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fB(mode);i=0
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
     nG+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nG-semi
 return(amp,hash_count,ent,first,nG,tuple(dist),other,x_count,semi
  )
def c8(data,mode,line_size,eol):
 raw=eP(data,mode)
 (amp,hash_count,ent,first,nG,dist,other,x_count,semi)=kp(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,og,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nG,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c8(data,alphabet_mode,line_size,eol)
def co(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fB(mode)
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
 back=bytes(out);again,_c,_s,_l=c8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nF(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=gG(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,x_count,
  mm)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"ampersand_chars":8*nS,"hash_chars":8*
  nw,"x_chars":8*x_count,"hex_digit_chars":8*mt,
  "semicolon_chars":8*mm,"other_body_chars":8*rn,
  "line_crlfs":8*len(eol)*og,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=co(hB,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"hent",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "entity_count",jD),("text_bytes",len(text)),("ampersand_count"
  ,nS),("hash_count",nw),("first_entity_pos",jf),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mt),("hex_digit_distribution",oD),(
  "other_body_chars",rn),("x_count",x_count),("semicolon_count",
  mm),("body_chars",k1))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"hent_text":text,"entity_chars":jD,"hent_data":
  payload,"hent_encoded":r3}
def iy(byte,mode):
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
def fw(data,mode):
 return"".join(iy(byte,mode)for byte in data).encode("ascii")
def gF(mode):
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
def mN(raw,mode):
 dist=[0]*16;ent=0;first= -1;nG=0;mX=0;sk=0;space=0
 pat=gF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mX+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));sk+=lead
   for c in digits:
    nG+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mX-nG-space
 return(mX,sk,ent,first,nG,tuple(dist),other,space,
  nG-sk)
def dG(data,mode,line_size,eol):
 raw=fw(data,mode)
 (mX,sk,ent,first,nG,dist,other,space,q3)=mN(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mX,sk,ent,first,og,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nG,
  dist,other,space,q3)
 return body,encoded_chars,stats,lines
def ix(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dG(data,alphabet_mode,line_size,eol)
def c5(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gF(mode)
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
 back=bytes(out);again,_c,_s,_l=dG(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pN(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=ix(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,x_count,
  mm)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"backslash_chars":8*nS,
  "leading_zero_hex_digit_chars":8*nw,"other_hex_digit_chars":8*
  mm,"space_chars":8*x_count,"other_body_chars":8*rn,
  "line_crlfs":8*len(eol)*og,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=c5(hB,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"css",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("backslash_count"
  ,nS),("leading_zero_hex_digit_count",nw),(
  "first_escape_pos",jf),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mt),(
  "hex_digit_distribution",oD),("other_body_chars",rn),(
  "space_count",x_count),("other_hex_digit_count",mm),(
  "body_chars",k1))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"css_text":text,"escape_chars":jD,"css_data":
  payload,"css_encoded":r3}
def ku(byte,mode):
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
def gK(data,mode):
 return"".join(ku(byte,mode)for byte in data).encode("ascii")
def iB(mode):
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
def pp(raw,mode):
 dist=[0]*16;ent=0;first= -1;nG=0;mX=0;u_count=0;brace=0;ny=0
 pat=iB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mX+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    ny+=1
   for c in digits:
    nG+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mX-u_count-brace-nG
 return(mX,u_count,ent,first,nG,tuple(dist),other,brace,
  ny)
def eQ(data,mode,line_size,eol):
 raw=gK(data,mode)
 (mX,u_count,ent,first,nG,dist,other,brace,ny)=pp(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mX,u_count,ent,first,og,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nG,
  dist,other,brace,ny)
 return body,encoded_chars,stats,lines
def kt(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eQ(data,alphabet_mode,line_size,eol)
def dM(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=iB(mode)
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
 back=bytes(out);again,_c,_s,_l=eQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def si(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=kt(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,x_count,
  mm)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"backslash_chars":8*nS,"u_chars":8*
  nw,"brace_chars":8*x_count,"hex_digit_chars":8*mt,
  "other_body_chars":8*rn,"line_crlfs":8*len(eol)*og,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qG else 8*
  len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=dM(hB,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"js",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("backslash_count"
  ,nS),("u_count",nw),("first_escape_pos",jf),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mt),("hex_digit_distribution",oD),(
  "other_body_chars",rn),("brace_count",x_count),(
  "first_hex_digit_one_count",mm),("body_chars",k1))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"js_text":text,"escape_chars":jD,"js_data":payload
  ,"js_encoded":r3}
def fI(byte,mode):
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
def dV(data,mode):
 return"".join(fI(byte,mode)for byte in data).encode("ascii")
def eV(mode):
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
def iF(raw,mode):
 dist=[0]*16;ent=0;first= -1;nG=0;mX=0;x_count=0;brace=0;ny=0
 pat=eV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mX+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    ny+=1
   for c in digits:
    nG+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mX-x_count-brace-nG
 return(mX,x_count,ent,first,nG,tuple(dist),other,brace,
  ny)
def cv(data,mode,line_size,eol):
 raw=dV(data,mode)
 (mX,x_count,ent,first,nG,dist,other,brace,ny)=iF(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mX,x_count,ent,first,og,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nG,
  dist,other,brace,ny)
 return body,encoded_chars,stats,lines
def fH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cv(data,alphabet_mode,line_size,eol)
def ca(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eV(mode)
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
 back=bytes(out);again,_c,_s,_l=cv(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mh(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=fH(payload,alphabet_mode,
  line_size,eol)
 (nS,nw,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,x_count,
  mm)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"backslash_chars":8*nS,"x_chars":8*
  nw,"brace_chars":8*x_count,"hex_digit_chars":8*mt,
  "other_body_chars":8*rn,"line_crlfs":8*len(eol)*og,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qG else 8*
  len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=ca(hB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"regex",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("backslash_count"
  ,nS),("x_count",nw),("first_escape_pos",jf),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mt),("hex_digit_distribution",oD),(
  "other_body_chars",rn),("brace_count",x_count),(
  "first_hex_digit_one_count",mm),("body_chars",k1))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"regex_text":text,"escape_chars":jD,"regex_data":
  payload,"regex_encoded":r3}
ey={}
def rB(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gy(packed_bytes,n,coder="lzma2",ob="identifiers",bcj
 =False,jh=False,files=1,folders=None,f2=None,
 hE=None):
 if folders is None:
  folders=1;f2=[packed_bytes];hE=[n]
 pack=(1+rB(0)+rB(folders)+1+sum(rB(x)for x in
  f2)+1+1+4*folders+1)
 if coder=="lzma1":
  ho=1+3+rB(5)+5
 elif coder=="copy":
  ho=1+1
 else:
  ho=1+1+rB(1)+1
 if bcj:
  ho+=1+4
 unpack=(1+1+rB(folders)+1+folders*(rB(2 if bcj else 1)+
  ho)+1+sum(rB(x)for x in hE)+(rB(n)if bcj
  else 0)+1+1+4*folders+1)
 if ob=="none":
  name_prop=0;name_bytes=0
 elif ob=="x":
  name_bytes=4;name_prop=1+rB(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rB(1+24*files)+1+24*files
 lk=(1+rB(files)+name_prop+(32 if jh else 0)+1)
 total=1+1+pack+unpack+1+lk+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":lk,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jX(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,j4=False,q0=4,coder="lzma2",
 container_mode="primary",ob="identifiers",solid=None,bcj=False,
 jh=False):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 wlit=max(1,m5(v))if v else 0
 no=chunk_size if coder=="lzma2"else max(1,n)
 kT=[seq[i:i+no]for i in range(0,n,no)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dA=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;ef=0;hY=0
 packed_bits=0;k0=0;decoded=[];ok=True;f2=[]
 for ci,chunk in enumerate(kT):
  base=ci*no;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;jv=0;counts["uncompressed_chunk"]+=1
   k0+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    k0))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hY+=pad;packed_bits+=payload+pad
   f2.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,jv,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=ky(chunk,i,window,max_len,overlap,j4)
   hz=ell<min_match
   if lazy and not hz and i+1<m:
    pX,_dn=ky(chunk,i+1,window,max_len,overlap,j4)
    if pX>=ell+1:
     hz=True
   if hz:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if q0>0 else[];tokens=[];mv=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qi=m5(ell)
    if q0>0 and arg in ring:
     slot=ring.index(arg);charge=4+qi;tkind="rep_match"
    else:
     slot= -1;charge=20+qi;tkind="explicit_match"
    if q0>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[q0:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mv+=charge
  if coder=="lzma1":
   choice="lzma";jv=0;payload=mv+32;pad=(-payload)%8;sZ=0
   reset="lzma1"
  else:
   hQ=mv+32;qw=(-hQ)%8;fp=m*wlit
   mA=(-fp)%8
   if 48+hQ+qw<=24+fp+mA:
    choice="lzma"
   else:
    choice="uncompressed"
   sZ=(24+fp+mA-(48+hQ+qw))
   if choice=="lzma":
    jv=48;payload=hQ;pad=qw;reset="dict+state+props"
   else:
    jv=24;payload=fp;pad=mA;reset="uncompressed"
    sZ= -sZ
  chunk_headers+=jv;hY+=pad;packed_bits+=jv+payload+pad
  f2.append((jv+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jv,payload,pad,sZ))
  if choice=="lzma":
   dA+=mv;ef+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    k0+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,k0))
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
   uncomp_bits+=payload;k0+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    k0))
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
 if solid=="nonsolid"and len(kT)>1:
  end_control=8*len(kT)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gy(packed_bytes,n,coder=coder,ob=ob,bcj=
   bcj,jh=jh,files=files,folders=len(kT)or 1,
   f2=f2 or[0],hE=[len(c)for c in
   kT]or[0])
 else:
  meta=gy(packed_bytes,n,coder=coder,ob=ob,bcj=
   bcj,jh=jh,files=files)
 signature=256;gc=8*meta["bytes"]
 if container_mode=="encoded_header":
  sc=meta["bytes"];f5=24+8*sc+8
  enc=gy(f5//8,sc);nr=1+enc["pack"]+enc["unpack"]+1
  gc=8*nr+f5
  meta=dict(meta,bytes=nr,encoded_header_packed=f5)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gc=0
 elif container_mode=="no_container":
  signature=0;gc=0
 gq=dA+uncomp_bits
 split={"signature":signature,"metadata":gc,"chunk_headers":
  chunk_headers,"tokens":gq,"end_marker":ef,
  "padding":hY,"end_control":end_control}
 total=sum(split.values());payload=gq+ef;header=total-payload
 fixed=total-gq
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kT),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
ey={}
def fK(byte,mode):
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
def dW(data,mode):
 return"".join(fK(byte,mode)for byte in data).encode("ascii")
def eW(mode):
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
def iG(raw,mode):
 dist=[0]*16;ent=0;first= -1;nG=0;dollar=0;quote=0;mX=0;u_count=0
 zero=0;one=0;pat=eW(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mX+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nG+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mX-u_count-zero-one-nG
 return(dollar,quote,mX,u_count,zero,one,ent,first,nG,tuple
  (dist),other)
def cw(data,mode,line_size,eol):
 raw=dW(data,mode)
 (dollar,quote,mX,u_count,zero,one,ent,first,nG,dist,other)\
  =iG(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mX,u_count,zero,one,ent,first,og,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nG,dist,other)
 return body,encoded_chars,stats,lines
def fJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cw(data,alphabet_mode,line_size,eol)
def cb(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eW(mode)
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
 back=bytes(out);again,_c,_s,_l=cw(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mo(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=fJ(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nS,u_count,zero_count,one_count,
  jD,jf,og,kn,max_line_len,mean_line_len
  ,mt,oD,rn)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nS,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mt,"other_body_chars":8*rn,"line_crlfs":8*len(eol)*
  og,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qG
  else 8*len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=cb(hB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"shell",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nS)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jf),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mt),(
  "hex_digit_distribution",oD),("other_body_chars",rn),(
  "body_chars",k1))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"shell_text":text,"escape_chars":jD,"shell_data":
  payload,"shell_encoded":r3}
gB=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fF(byte,mode):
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
def dN(data,mode):
 return"".join(fF(byte,mode)for byte in data).encode("ascii")
def eR(mode):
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
def iC(raw,mode):
 mb=mode in gB;dist=[0]*(8 if mb else 16);ent=0;first= -1
 dollar=0;quote=0;mX=0;u_count=0;x_count=0;jI=0;nG=0
 pat=eR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mX+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mb:
    jI+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nG+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mX-u_count-x_count-jI-nG
 return(dollar,quote,mX,u_count,x_count,jI,ent,first,
  nG,tuple(dist),other)
def cr(data,mode,line_size,eol):
 raw=dN(data,mode)
 (dollar,quote,mX,u_count,x_count,jI,ent,first,nG,
  dist,other)=iC(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fF(byte,mode).encode("ascii")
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
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mX,u_count,x_count,jI,ent,first,
  og,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nG,dist,other)
 return body,encoded_chars,stats,lines
def fE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cr(data,alphabet_mode,line_size,eol)
def b5(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eR(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gB:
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
 back=bytes(out);again,_c,_s,_l=cr(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ma(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=fE(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nS,u_count,x_count,octal_digit_count,
  jD,jf,og,kn,max_line_len,mean_line_len
  ,mt,oD,rn)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nS,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mt,"other_body_chars":8*rn,"line_crlfs":8*len(eol)*
  og,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qG
  else 8*len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=b5(hB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"octal",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nS)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jf),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mt),("digit_distribution",oD),("other_body_chars",
  rn),("body_chars",k1))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"octal_text":text,"escape_chars":jD,"octal_data":
  payload,"octal_encoded":r3}
cX=("octalesc",)
def iA(byte,mode):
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
def fC(data,mode):
 return"".join(iA(byte,mode)for byte in data).encode("ascii")
def gI(mode):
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
def mP(raw,mode):
 mb=mode in cX;dist=[0]*(8 if mb else 16);ent=0
 first= -1;dollar=0;quote=0;mX=0;u_count=0;x_count=0;jI=0;nG=0
 pat=gI(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mX+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mb:
    jI+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nG+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mX-u_count-x_count-jI-nG
 return(dollar,quote,mX,u_count,x_count,jI,ent,first,
  nG,tuple(dist),other)
def dK(data,mode,line_size,eol):
 raw=fC(data,mode)
 (dollar,quote,mX,u_count,x_count,jI,ent,first,nG,
  dist,other)=mP(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=iA(byte,mode).encode("ascii")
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
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mX,u_count,x_count,jI,ent,first,
  og,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nG,dist,other)
 return body,encoded_chars,stats,lines
def iz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dK(data,alphabet_mode,line_size,eol)
def c9(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gI(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cX:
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
 back=bytes(out);again,_c,_s,_l=dK(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p9(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=iz(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nS,u_count,x_count,octal_digit_count,
  jD,jf,og,kn,max_line_len,mean_line_len
  ,mt,oD,rn)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nS,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mt,"other_body_chars":8*rn,"line_crlfs":8*len(eol)*
  og,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qG
  else 8*len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=c9(hB,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"hex",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nS)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jf),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mt),("digit_distribution",oD),("other_body_chars",
  rn),("body_chars",k1))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"hex_text":text,"escape_chars":jD,"hex_data":
  payload,"hex_encoded":r3}
ft=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bI=("octalesc",)
def eN(byte,mode):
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
def c4(data,mode):
 return"".join(eN(byte,mode)for byte in data).encode("ascii")
def dE(mode):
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
def eL(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gD(raw,mode):
 iZ=mode in ft;mb=mode in bI
 if iZ:
  dist=[0]*2
 elif mb:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;mX=0;zero_count=0;x_count=0
 jI=0;nG=0;hg=0;pat=dE(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eL(m,mode);b_count+=token.count(98)
   mX+=token.count(92);x_count+=token.count(120)
   if iZ:
    hg+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mb:
    jI+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nG+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-mX-zero_count-x_count-jI\
  -nG
 return(b_count,one_count,mX,zero_count,x_count,jI,ent,
  first,nG,tuple(dist),other,hg)
def b2(data,mode,line_size,eol):
 raw=c4(data,mode)
 (b_count,one_count,mX,zero_count,x_count,jI,ent,first,
  nG,dist,other,hg)=gD(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eN(byte,mode).encode("ascii")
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
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,mX,zero_count,x_count,jI,ent,
  first,og,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nG,dist,other,hg)
 return body,encoded_chars,stats,lines
def eM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b2(data,alphabet_mode,line_size,eol)
def bJ(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dE(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eL(m,mode)
   if mode in ft:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bI:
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
 back=bytes(out);again,_c,_s,_l=b2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iY(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=eM(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nS,zero_count,x_count,octal_digit_count,
  jD,jf,og,kn,max_line_len,mean_line_len
  ,mt,oD,rn,binary_digit_count)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nS,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mt,"other_body_chars":8*rn,
  "line_crlfs":8*len(eol)*og,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qG else 8*len(jp),"footer_crlf":0 if
  qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=bJ(hB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"binary",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nS),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jf),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mt),(
  "digit_distribution",oD),("other_body_chars",rn),(
  "body_chars",k1),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"binary_text":text,"escape_chars":jD,"binary_data"
  :payload,"binary_encoded":r3}
eu=("primary","boundary","check","minimal","chrprint")
bu=("primary","boundary","check","minimal","chrprint",
 "dent")
bp=("binesc",);bv=("octalesc",)
def dJ(byte,mode):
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
def cm(data,mode):
 return"".join(dJ(byte,mode)for byte in data).encode("ascii"
  )
def c6(mode):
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
def dH(m,mode):
 return m.group(1)
def fx(raw,mode):
 hv=mode in bu;iZ=mode in bp
 mb=mode in bv
 if hv:
  dist=[0]*10
 elif iZ:
  dist=[0]*2
 elif mb:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;mX=0;binary_digit_count=0
 x_count=0;jI=0;nG=0;pat=c6(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dH(m,mode);d_count+=token.count(100)
   mX+=token.count(92);x_count+=token.count(120)
   if hv:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iZ:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mb:
    jI+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nG+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-mX-binary_digit_count-x_count\
  -jI-nG
 total_digit_count=decimal_digit_count+binary_digit_count+jI+nG
 return(d_count,decimal_digit_count,mX,binary_digit_count,x_count,
  jI,ent,first,nG,tuple(dist),other,total_digit_count)
def bK(data,mode,line_size,eol):
 raw=cm(data,mode)
 (d_count,decimal_digit_count,mX,binary_digit_count,x_count,
  jI,ent,first,nG,dist,other,total_digit_count)=fx(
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
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,mX,binary_digit_count,x_count,
  jI,ent,first,og,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nG,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bK(data,alphabet_mode,line_size,eol)
def bA(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=c6(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dH(m,mode)
   if mode in eu:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bp:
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
 back=bytes(out);again,_c,_s,_l=bK(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hu(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=dI(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nS,binary_digit_count,x_count,
  octal_digit_count,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,
  total_digit_count)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nS,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mt,"other_body_chars":8*
  rn,"line_crlfs":8*len(eol)*og,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qG else 8*len(jp),
  "footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=bA(hB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"decimal",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nS),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jf),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mt),("digit_distribution",
  oD),("other_body_chars",rn),("body_chars",k1),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"decimal_text":text,"escape_chars":jD,
  "decimal_data":payload,"decimal_encoded":r3}
eB=("primary","boundary","check","minimal","chrprint")
by=("primary","boundary","check","minimal","chrprint")
bc=("descesc","dent");br=("binesc",)
bz=("octalesc",)
def dX(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def df(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dZ(byte,mode):
 if mode=="minimal":
  return"\\t"+df(byte)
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
  return"\\t"+dX(byte)
 return"\\t"+dX(byte)
def cx(data,mode):
 return"".join(dZ(byte,mode)for byte in data).encode("ascii"
  )
def dg(mode):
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
def cd(m,mode):
 return m.group(1)
def fM(raw,mode):
 ij=mode in by
 hv=mode in bc
 iZ=mode in br;mb=mode in bz
 if ij:
  dist=[0]*3
 elif hv:
  dist=[0]*10
 elif iZ:
  dist=[0]*2
 elif mb:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;mX=0;decimal_digit_count=0
 x_count=0;jI=0;nG=0;pat=dg(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cd(m,mode)
   t_count+=token.count(116);mX+=token.count(92);x_count+=token.count(120)
   if ij:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hv:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iZ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mb:
    jI+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nG+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-mX-decimal_digit_count\
  -x_count-jI-nG
 total_digit_count=ternary_digit_count+decimal_digit_count+jI+nG
 return(t_count,ternary_digit_count,mX,decimal_digit_count,x_count
  ,jI,ent,first,nG,tuple(dist),other,total_digit_count)
def bS(data,mode,line_size,eol):
 raw=cx(data,mode)
 (t_count,ternary_digit_count,mX,decimal_digit_count,x_count,
  jI,ent,first,nG,dist,other,total_digit_count)=fM(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dZ(byte,mode).encode("ascii")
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
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,mX,decimal_digit_count,x_count
  ,jI,ent,first,og,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nG,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bS(data,alphabet_mode,line_size,eol)
def bF(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dg(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cd(m,mode)
   if mode in eB:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in br:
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
def ii(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=dY(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nS,decimal_digit_count,x_count,
  octal_digit_count,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,
  total_digit_count)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nS,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mt,"other_body_chars":8*
  rn,"line_crlfs":8*len(eol)*og,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qG else 8*len(jp),
  "footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=bF(hB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"ternary",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nS),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jf),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mt),("digit_distribution",
  oD),("other_body_chars",rn),("body_chars",k1),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"ternary_text":text,"escape_chars":jD,
  "ternary_data":payload,"ternary_encoded":r3}
cl=("primary","boundary","check","minimal","chrprint")
a5=("primary","boundary","check","minimal",
 "chrprint")
aZ=("ternesc",);aY=("descesc","dent")
a3=("binesc",);a6=("octalesc",)
def b6(byte):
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
def aT(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def b8(byte,mode):
 if mode=="minimal":
  return"\\q"+bP(byte)
 if mode=="ternesc":
  return"\\t"+aT(byte)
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
  return"\\q"+b6(byte)
 return"\\q"+b6(byte)
def bD(data,mode):
 return"".join(b8(byte,mode)for byte in data).encode(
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
def dc(raw,mode):
 eo=mode in a5
 ij=mode in aZ
 hv=mode in aY
 iZ=mode in a3
 mb=mode in a6
 if eo:
  dist=[0]*4
 elif ij:
  dist=[0]*3
 elif hv:
  dist=[0]*10
 elif iZ:
  dist=[0]*2
 elif mb:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;mX=0;ternary_digit_count=0
 x_count=0;jI=0;nG=0;pat=bQ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bt(m,mode)
   q_count+=token.count(113);mX+=token.count(92);x_count+=token.count(120)
   if eo:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ij:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hv:
    for c in digits:
     dist[c-48]+=1
   elif iZ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mb:
    jI+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nG+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-mX-ternary_digit_count\
  -x_count-jI-nG
 total_digit_count=quaternary_digit_count+ternary_digit_count+jI\
  +nG
 return(q_count,quaternary_digit_count,mX,ternary_digit_count,
  x_count,jI,ent,first,nG,tuple(dist),other,
  total_digit_count)
def bo(data,mode,line_size,eol):
 raw=bD(data,mode)
 (q_count,quaternary_digit_count,mX,ternary_digit_count,x_count,
  jI,ent,first,nG,dist,other,total_digit_count)=dc(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=b8(byte,mode).encode("ascii")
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
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,mX,ternary_digit_count,
  x_count,jI,ent,first,og,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nG,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def b7(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bo(data,alphabet_mode,line_size,eol)
def a8(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bQ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bt(m,mode)
   if mode in cl:
    value=int(digits,4)
   elif mode in aZ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a3:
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
 back=bytes(out);again,_c,_s,_l=bo(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def en(seq,line_size=64,alphabet_mode="primary",hZ
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=b7(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nS,ternary_digit_count,x_count,
  octal_digit_count,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,
  total_digit_count)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nS,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mt,
  "other_body_chars":8*rn,"line_crlfs":8*len(eol)*og,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qG else 8*
  len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=a8(hB,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"quaternary",data_mode,n,8*len(jw),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nS),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jf),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mt),("digit_distribution",
  oD),("other_body_chars",rn),("body_chars",k1),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"quaternary_text":text,"escape_chars":jD,
  "quaternary_data":payload,"quaternary_encoded":r3}
ez=("primary","boundary","check","minimal","chrprint")
bw=("primary","boundary","check","minimal","chrprint")
a0=("quatesc",);bb=("ternesc",)
ba=("descesc","dent");bq=("binesc",)
bx=("octalesc",)
def dQ(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dd(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aU(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def a9(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dS(byte,mode):
 if mode=="minimal":
  return"\\5"+dd(byte)
 if mode=="quatesc":
  return"\\q"+aU(byte)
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
  return"\\5"+dQ(byte)
 return"\\5"+dQ(byte)
def cu(data,mode):
 return"".join(dS(byte,mode)for byte in data).encode("ascii"
  )
def de(mode):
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
def b9(m,mode):
 return m.group(1)
def fG(raw,mode):
 h6=mode in bw
 eo=mode in a0
 ij=mode in bb
 hv=mode in ba
 iZ=mode in bq;mb=mode in bx
 if h6:
  dist=[0]*5
 elif eo:
  dist=[0]*4
 elif ij:
  dist=[0]*3
 elif hv:
  dist=[0]*10
 elif iZ:
  dist=[0]*2
 elif mb:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;mX=0
 quaternary_digit_count=0;x_count=0;jI=0;nG=0
 pat=de(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b9(m,mode)
   if h6:
    five_count+=token.count(53)
   mX+=token.count(92);x_count+=token.count(120)
   if h6:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif eo:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ij:
    for c in digits:
     dist[c-48]+=1
   elif hv:
    for c in digits:
     dist[c-48]+=1
   elif iZ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mb:
    jI+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nG+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-mX-quaternary_digit_count\
  -x_count-jI-nG
 total_digit_count=senary_digit_count+quaternary_digit_count+jI+nG
 return(five_count,senary_digit_count,mX,quaternary_digit_count,
  x_count,jI,ent,first,nG,tuple(dist),other,
  total_digit_count)
def bR(data,mode,line_size,eol):
 raw=cu(data,mode)
 (five_count,senary_digit_count,mX,quaternary_digit_count,x_count,
  jI,ent,first,nG,dist,other,total_digit_count)=fG(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dS(byte,mode).encode("ascii")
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
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,mX,quaternary_digit_count,
  x_count,jI,ent,first,og,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nG,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bR(data,alphabet_mode,line_size,eol)
def bE(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=de(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b9(m,mode)
   if mode in ez:
    value=int(digits,5)
   elif mode in a0:
    value=int(digits,4)
   elif mode in bb:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bq:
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
def h5(seq,line_size=64,alphabet_mode="primary",hZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=dR(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nS,quaternary_digit_count,x_count,
  octal_digit_count,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,
  total_digit_count)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nS,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mt,
  "other_body_chars":8*rn,"line_crlfs":8*len(eol)*og,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qG else 8*
  len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=bE(hB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"quinary",data_mode,n,8*len(jw),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nS),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jf),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mt),("digit_distribution",oD),("other_body_chars",
  rn),("body_chars",k1),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"quinary_text":text,"escape_chars":jD,
  "quinary_data":payload,"quinary_encoded":r3}
b0=("primary","boundary","check","minimal","chrprint")
a1=("primary","boundary","check","minimal",
 "chrprint")
af=("pentaicosesc",)
ab=("icositetresc",)
ae=("icositriesc",)
ao=("icosididesc",)
ap=("icosihenesc",)
aO=("icosaesc",);am=("enneaesc",)
ax=("octaesc",)
an=("heptaesc",)
aw=("hexaesc",)
aq=("pentaesc",)
ar=("tetraesc",);aF=("triesc",)
aD=("duoesc",);aJ=("unesc",)
aW=("nonesc",);aI=("octesc",)
aE=("septesc",);aX=("senesc",)
aP=("quinesc",);ay=("quatesc",)
aQ=("ternesc",);aN=("descesc","dent")
aV=("binesc",);a2=("octalesc",)
def bL(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOP"[v%26]);v//=26
 return"".join(reversed(out))
def bB(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJKLMNOP"[v%26]);v//=26
 return"".join(reversed(out))
def ad(byte):
 out=[];v=byte
 for _ in range(2):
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
def ai(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def aj(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def aK(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def au(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def ah(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def at(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def ak(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def al(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def aC(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def az(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def aH(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aR(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aG(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def aB(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aS(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aL(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aM(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bN(byte,mode):
 if mode=="minimal":
  return"\\z"+bB(byte)
 if mode=="pentaicosesc":
  return"\\y"+ad(byte)
 if mode=="icositetresc":
  return"\\k"+aa(byte)
 if mode=="icositriesc":
  return"\\g"+ac(byte)
 if mode=="icosididesc":
  return"\\v"+ai(byte)
 if mode=="icosihenesc":
  return"\\w"+aj(byte)
 if mode=="icosaesc":
  return"\\i"+aK(byte)
 if mode=="enneaesc":
  return"\\n"+ag(byte)
 if mode=="octaesc":
  return"\\o"+au(byte)
 if mode=="heptaesc":
  return"\\e"+ah(byte)
 if mode=="hexaesc":
  return"\\h"+at(byte)
 if mode=="pentaesc":
  return"\\p"+ak(byte)
 if mode=="tetraesc":
  return"\\q"+al(byte)
 if mode=="triesc":
  return"\\t"+aC(byte)
 if mode=="duoesc":
  return"\\d"+az(byte)
 if mode=="unesc":
  return"\\u"+aH(byte)
 if mode=="nonesc":
  return"\\9"+aR(byte)
 if mode=="octesc":
  return"\\8"+aG(byte)
 if mode=="septesc":
  return"\\7"+aB(byte)
 if mode=="senesc":
  return"\\6"+aS(byte)
 if mode=="quinesc":
  return"\\5"+aL(byte)
 if mode=="quatesc":
  return"\\q"+av(byte)
 if mode=="ternesc":
  return"\\t"+aM(byte)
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
  return"\\z"+bL(byte)
 return"\\z"+bL(byte)
def bs(data,mode):
 return"".join(bN(byte,mode)for byte in data).encode(
  "ascii")
def bC(mode):
 if mode=="minimal":
  return re.compile(
   rb"\\z(0|[1-9ABCDEFGHIJKLMNOP][0-9ABCDEFGHIJKLMNOP]{0,1})")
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
 return re.compile(rb"\\z([0-9ABCDEFGHIJKLMNOP]{2})")
def bn(m,mode):
 return m.group(1)
def cq(raw,mode):
 dp=mode in a1
 cT=mode in af
 bZ=mode in ab
 cQ=mode in ae
 dr=mode in ao
 dt=mode in ap
 hI=mode in aO
 dk=mode in am
 ek=mode in ax
 dm=mode in an
 eh=mode in aw
 dw=mode in aq
 dz=mode in ar
 fm=mode in aF
 e7=mode in aD
 gu=mode in aJ
 jH=mode in aW
 ge=mode in aI
 fi=mode in aE
 jU=mode in aX
 h6=mode in aP
 eo=mode in ay
 ij=mode in aQ
 hv=mode in aN
 iZ=mode in aV
 mb=mode in a2
 if dp:
  dist=[0]*26
 elif cT:
  dist=[0]*25
 elif bZ:
  dist=[0]*24
 elif cQ:
  dist=[0]*23
 elif dr:
  dist=[0]*22
 elif dt:
  dist=[0]*21
 elif hI:
  dist=[0]*20
 elif dk:
  dist=[0]*19
 elif ek:
  dist=[0]*18
 elif dm:
  dist=[0]*17
 elif eh:
  dist=[0]*16
 elif dw:
  dist=[0]*15
 elif dz:
  dist=[0]*14
 elif fm:
  dist=[0]*13
 elif e7:
  dist=[0]*12
 elif gu:
  dist=[0]*11
 elif jH:
  dist=[0]*9
 elif ge:
  dist=[0]*8
 elif fi:
  dist=[0]*7
 elif jU:
  dist=[0]*6
 elif h6:
  dist=[0]*5
 elif eo:
  dist=[0]*4
 elif ij:
  dist=[0]*3
 elif hv:
  dist=[0]*10
 elif iZ:
  dist=[0]*2
 elif mb:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;z_count=0;hexaicosary_digit_count=0;mX=0
 pentaicosary_digit_count=0;x_count=0;jI=0;nG=0
 pat=bC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bn(m,mode)
   if dp:
    z_count+=token.count(122)
   mX+=token.count(92);x_count+=token.count(120)
   if dp:
    hexaicosary_digit_count+=len(digits)
    for c in digits:
     dist[25 if c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77
      else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif cT:
    pentaicosary_digit_count+=len(digits)
    for c in digits:
     dist[24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if c==76
      else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif bZ:
    for c in digits:
     dist[23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cQ:
    for c in digits:
     dist[22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dr:
    for c in digits:
     dist[21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dt:
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif hI:
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dk:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif ek:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dm:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eh:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dw:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dz:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif fm:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif e7:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif gu:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif jH:
    for c in digits:
     dist[c-48]+=1
   elif ge:
    for c in digits:
     dist[c-48]+=1
   elif fi:
    for c in digits:
     dist[c-48]+=1
   elif jU:
    for c in digits:
     dist[c-48]+=1
   elif h6:
    for c in digits:
     dist[c-48]+=1
   elif eo:
    for c in digits:
     dist[c-48]+=1
   elif ij:
    for c in digits:
     dist[c-48]+=1
   elif hv:
    for c in digits:
     dist[c-48]+=1
   elif iZ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mb:
    jI+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nG+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-z_count-hexaicosary_digit_count-mX-pentaicosary_digit_count\
  -x_count-jI-nG
 total_digit_count=hexaicosary_digit_count+pentaicosary_digit_count+jI\
  +nG
 return(z_count,hexaicosary_digit_count,mX,
  pentaicosary_digit_count,x_count,jI,ent,first,nG,tuple(
  dist),other,total_digit_count)
def a7(data,mode,line_size,eol):
 raw=bs(data,mode)
 (z_count,hexaicosary_digit_count,mX,pentaicosary_digit_count,
  x_count,jI,ent,first,nG,dist,other,total_digit_count)=cq(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bN(byte,mode).encode("ascii")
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
 og=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(z_count,hexaicosary_digit_count,mX,
  pentaicosary_digit_count,x_count,jI,ent,first,og,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nG,dist,other,total_digit_count)
 return body,encoded_chars,stats,lines
def bM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a7(data,alphabet_mode,line_size,eol)
def a4(body,mode,line_size,eol,nQ):
 if not body:
  return b""if not nQ else None
 pJ=[];pos=0
 for idx,ln in enumerate(nQ):
  rQ=body[pos:pos+ln]
  if len(rQ)!=ln:
   return None
  pos+=ln;pJ.append(rQ)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pJ:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pJ)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bC(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bn(m,mode)
   if mode in b0:
    value=int(digits,26)
   elif mode in af:
    value=int(digits,25)
   elif mode in ab:
    value=int(digits,24)
   elif mode in ae:
    value=int(digits,23)
   elif mode in ao:
    value=int(digits,22)
   elif mode in ap:
    value=int(digits,21)
   elif mode in aO:
    value=int(digits,20)
   elif mode in am:
    value=int(digits,19)
   elif mode in ax:
    value=int(digits,18)
   elif mode in an:
    value=int(digits,17)
   elif mode in aw:
    value=int(digits,16)
   elif mode in aq:
    value=int(digits,15)
   elif mode in ar:
    value=int(digits,14)
   elif mode in aF:
    value=int(digits,13)
   elif mode in aD:
    value=int(digits,12)
   elif mode in aJ:
    value=int(digits,11)
   elif mode in aW:
    value=int(digits,9)
   elif mode in aI:
    value=int(digits,8)
   elif mode in aE:
    value=int(digits,7)
   elif mode in aX:
    value=int(digits,6)
   elif mode in aP:
    value=int(digits,5)
   elif mode in ay:
    value=int(digits,4)
   elif mode in aQ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aV:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a2:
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
 back=bytes(out);again,_c,_s,_l=a7(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def do(seq,line_size=64,alphabet_mode="primary",
 hZ="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gS(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oG=(data_bits+7)//8;data_bytes=dict_bytes+oG
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oG*8-data_bits)).to_bytes(oG,"big")if oG else b""
  else:
   sym=bytes(oG)
  payload=dictionary+sym;byte_pad=oG*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jx=(f"-----begin {member_name}-----")
  jp=(f"-----end {member_name}-----")
 else:
  jx=(f"-----BEGIN {member_name}-----")
  jp=(f"-----END {member_name}-----")
 jw=jx.encode()+eol;jo=jp.encode()+eol
 r3,k1,stats,lines=bM(payload,alphabet_mode
  ,line_size,eol)
 (z_count,hexaicosary_digit_count,nS,pentaicosary_digit_count,
  x_count,octal_digit_count,jD,jf,og,kn,
  max_line_len,mean_line_len,mt,oD,rn,
  total_digit_count)=stats
 od=len(lines)
 qG=container_mode in("no_header_footer","header_footer_excluded")
 lu=b""if qG else jw
 lv=b""if qG else jo;body=r3+(eol if lines else b"")
 text=lu+body+lv
 split={"header":0 if qG else 8*len(jx),"header_crlf":0 if
  qG else 8*len(eol),"z_chars":8*z_count,"hexaicosary_digit_chars":
  8*hexaicosary_digit_count,"backslash_chars":8*nS,
  "pentaicosary_digit_chars":8*pentaicosary_digit_count,"x_chars":8*
  x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mt,"other_body_chars":8*rn,"line_crlfs":8*len(eol)*
  og,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qG
  else 8*len(jp),"footer_crlf":0 if qG else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h3=data_bits;jv=total-h3;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qG:
   if not raw.startswith(jw):
    ok=False
   raw=raw[len(jw):]
   if not raw.endswith(jo):
    ok=False
   raw=raw[:len(raw)-len(jo)]if jo else raw
  hB=raw
  if hB!=body:
   ok=False
  h0=a4(hB,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if h0 is None:
   ok=False;h0=b""
  la=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h0)!=la:
   ok=False
  if alphabet_mode=="check":
   if len(h0)<4:
    ok=False;h0=b""
   else:
    body,chk=(h0[:-4],h0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h0=body
  if h0!=payload:
   ok=False
  if len(h0)!=data_bytes:
   ok=False
  fork=h0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k0=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k0+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k0))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jv/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jv\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oj=((0,n,"icosididary",data_mode,n,8*len(jw),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jx,member_name,line_size,alphabet_mode,line_size,
  data_bytes,od,len(jw),k1,og,byte_pad,len
  (text),k1,od,jD,len(jo),len(
  jo),len(text),line_size,data_mode,len(jw),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jx.encode()),tuple(jp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jw)),("data_bytes",data_bytes),("lines",
  od),("encoded_chars",k1),("line_breaks",og),(
  "escape_count",jD),("text_bytes",len(text)),("z_count",z_count
  ),("hexaicosary_digit_count",hexaicosary_digit_count),(
  "backslase_count",nS),("pentaicosary_digit_count",
  pentaicosary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jf),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mt),("digit_distribution",oD),("other_body_chars",
  rn),("body_chars",k1),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jv,"preamble":jv,
  "payload":h3,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oj,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*og,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jv,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+og,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+og,"archive_pad_bytes":og,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(od,k1,og,k1),
  "trailer_hex":(tuple(jo),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jw),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jw),"main_block":len
  (jw),"file_block":len(jw),"archive_block_bytes":len(
  jw)+len(jo),"dir_offset":len(jw),
  "dir_length":od,"offsets":(len(jw),),"header_bytes":
  jw,"hexaicosary_text":text,"escape_chars":jD,
  "hexaicosary_data":payload,"hexaicosary_encoded":r3}
def bY(ids):
 key=tuple(ids)
 if key in ey:
  return ey[key]
 result=aA(list(ids));ey[key]=result
 return result
def aA(ids):
 freq=jq(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dx(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=do(ids)
 ck=float(do(ids,alphabet_mode=
  "pentaicosesc")["total"])
 bH=float(do(ids,alphabet_mode=
  "icositetresc")["total"])
 cj=float(do(ids,alphabet_mode=
  "icositriesc")["total"])
 cO=float(do(ids,alphabet_mode="icosididesc"
  )["total"])
 cP=float(do(ids,alphabet_mode="icosihenesc"
  )["total"])
 f6=float(do(ids,alphabet_mode="icosaesc")[
  "total"])
 cF=float(do(ids,alphabet_mode="enneaesc")[
  "total"])
 dv=float(do(ids,alphabet_mode="octaesc")[
  "total"])
 cM=float(do(ids,alphabet_mode="heptaesc")[
  "total"])
 dn=float(do(ids,alphabet_mode="hexaesc")[
  "total"])
 cS=float(do(ids,alphabet_mode="pentaesc")[
  "total"])
 cV=float(do(ids,alphabet_mode="tetraesc")[
  "total"])
 eq=float(do(ids,alphabet_mode="triesc")[
  "total"])
 eb=float(do(ids,alphabet_mode="duoesc")[
  "total"])
 fq=float(do(ids,alphabet_mode="unesc")["total"
  ])
 hV=float(do(ids,alphabet_mode="nonesc")["total"]
  )
 fc=float(do(ids,alphabet_mode="octesc")[
  "total"])
 ep=float(do(ids,alphabet_mode="septesc")[
  "total"])
 h8=float(do(ids,alphabet_mode="senesc")["total"]
  )
 gh=float(h5(ids)["total"])
 dy=float(en(ids)["total"])
 gp=float(ii(ids)["total"])
 fR=float(hu(ids)["total"])
 hh=float(iY(ids)["total"])
 nH=float(p9(ids)["total"]);jJ=float(ma(ids)["total"])
 jZ=float(mo(ids)["total"])
 jN=float(mh(ids)["total"]);qe=float(si(ids)["total"])
 ng=float(pN(ids)["total"]);lD=float(nF(ids)["total"])
 mz=float(oN(ids)["total"]);mD=float(oP(ids)["total"])
 mf=float(on(ids)["total"]);oi=float(qS(ids)["total"])
 qW=float(sN(ids)["total"]);he=float(iV(ids)["total"])
 oV=float(ry(ids)["total"])
 g8=float(iQ(ids)["total"])
 ha=float(iS(ids)["total"])
 g9=float(iR(ids)["total"])
 hd=float(iU(ids)["total"])
 g6=float(iO(ids)["total"])
 g7=float(iP(ids)["total"])
 hc=float(iT(ids)["total"])
 mH=float(oU(ids)["total"]);oT=float(rw(ids)["total"])
 oQ=float(rt(ids)["total"]);nJ=float(qb(ids)["total"])
 nI=float(qa(ids)["total"]);nD=float(p7(ids)["total"])
 oR=float(ru(ids)["total"]);oh=float(qR(ids)["total"])
 o0=float(rA(ids)["total"]);mV=float(py(ids)["total"])
 nP=float(qk(ids)["total"]);mW=float(pz(ids)["total"])
 m4=float(pF(ids)["total"]);os=float(qX(ids)["total"])
 px=float(rI(ids)["total"]);kZ=float(nf(ids)["total"])
 oJ=float(rm(ids)["total"])
 h9=float(jX(ids)["total"])
 oY=float(rz(ids)["total"]);mI=float(oZ(ids)["total"])
 lx=float(nE(ids)["total"]);rx=float(tk(ids)["total"])
 i4=float(kM(ids)["total"]);n4=float(qz(ids)["total"])
 eZ=float(fN(ids,0.5)[0])if n else 0.0
 jF=float(lS(ids)["total"])
 lT=float(n2(ids)["total"]);lQ=float(nZ(ids)["total"])
 nY=float(qv(ids)["total"]);lR=float(n0(ids)["total"])
 n1=float(qx(ids)["total"])
 ic=float(j2(ids)["total"])
 nX=float(qr(ids)["total"]);mJ=float(o1(ids)["total"])
 hk=float(i3(ids)["total"])
 fS=float(hw(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];r0=k4(ids)
 pm_c=sI(ids);gol=jt(ids);rans_c=oq(ids);tans_c=oI(ids)
 nO,_,_=hH(freq)
 lE=float(sum(f*nO[x]for x,f in freq.items()))
 gm=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sj=n*h_bits;_,qu=sn(ids);bwt=pE(ids);ppm=qU(ids)
 ctw=pO(ids);rep=fg(ids);dmc=pU(ids)
 lU=float(n3(ids)["total"])
 hX=[("hexaicosary",b_lz),("pentaicosary",ck),(
  "icositetradary",bH),("icositridary",
  cj),("icosididary",cO),("icosihenary",
  cP),("icosary",f6),("enneadecary",
  cF),("octodecary",dv),("heptadecary",
  cM),("hexadecary",dn),("pentadecary",
  cS),("tetradecary",cV),("tridecary",
  eq),("duodecary",eb),("undecary",
  fq),("nonary",hV),("octonary",fc),(
  "septenary",ep),("senary",h8),("quinary",
  gh),("quaternary",dy),("ternary",gp
  ),("decimal",fR),("binary",hh),("hex",nH),(
  "octal",jJ),("shell",jZ),("regex",jN),("js",
  qe),("css",ng),("hent",lD),("uesc",mz),(
  "utf7",mD),("puny",mf),("pct",oi),("qp",qW
  ),("base91",he),("z85",oV),("base45",g8),(
  "base62",ha),("base58",g9),("base85",hd),
  ("base16",g6),("base32",g7),("base64",hc)
  ,("yenc",mH),("xxe",oT),("uue",oQ),("hqx",
  nJ),("hog",nI),("grp",nD),("wad",oR),("pak"
  ,oh),("zoo",o0),("arc",mV),("lha",nP),(
  "arj",mW),("cab",m4),("rar",os),("ar",px),(
  "cpio",kZ),("tar",oJ),("7z",h9),("zip",
  oY),("zlib",mI),("gzip",lx),("xz",rx),(
  "bzip2",i4),("lzx",n4),("lznt1",jF),("lzrw",
  lT),("lzjb",lQ),("lzf",nY),("lzma",lR),(
  "lzo",n1),("snappy",ic),("lz4",nX),("zstd",
  mJ),("brotli",hk),("deflate",fS),("lzss",
  lU),("lzw",float(qy(ids)["total"])),("lz77",lU),(
  "adaptive_huffman",float(fO(ids))),("elias_delta",float(
  r0["totals"]["delta"])),("elias_gamma",float(r0["totals"][
  "gamma"])),("elias_omega",float(r0["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",lE),("shannon_length",gm),("fixed_length",
  float(n*m5(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",sj),("arithmetic_terminated",sj+2 if n
  else 0.0),("adaptive_arithmetic",eZ),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",qu)]
 i7=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hX)
 elems=core["elements"];counts=core["counts"];nU=counts.get("literal",0)
 rep_n=0;lc=0;s7=nU;hP=core["archive_blocks"]
 fo=core["extra_n"];rN=core["chunks"]
 def oF(vals):
  return(r12(sx(vals)),r12(n9(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sJ(vals)))
 def nk(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kU(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qm=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 sl=sorted(qm,key=lambda r:(-r[1],repr(r[0])))[:10]
 lM=sorted(qm,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=m5(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mq=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "z_chars",split["z_chars"]),("hexaicosary_digit_chars",split[
  "hexaicosary_digit_chars"]),("backslash_chars",split["backslash_chars"]
  ),("pentaicosary_digit_chars",split["pentaicosary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 sZ=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];i5=[e[6]for e in elems]
 gg=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sj),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),s7,nU,rep_n,lc,rN,
  hP,fo,n,r12(ratio(s7,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+lc,s7)),oF(ml_vals),oF(of_vals)
  ,oF(i5),nk(ml_vals),nk(of_vals),nk
  (core["rep_slots"]),nk([e[2]for e in elems]),mq,(core[
  "wlit"],core["chunk_size"],core["window"]),(rN,hP,
  fo),(s7,rN,n),tuple(sl),tuple(lM),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sZ,kU((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kU((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rN,rN),("header_block",hP,rN),(
  "extra_block",fo,rN),("token",s7,s7),(
  "literal",nU,s7),("rep_match",rep_n,s7),(
  "explicit_match",lc,s7),("match",rep_n+lc,s7)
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
 j5=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jL,prev=[],None
 for k in ks:
  pc=do(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rW=(0.0,)*6
  else:
   rW=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jL.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rW);prev=vals
 cN=(gg,i7,j5,tuple(
  jL))
 primary=per_token
 def j6(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=do(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kN(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 ik=[j6("line_76",line_size=76),j6("line_72",
  line_size=72),j6("no_wrapping",line_size=0),j6(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),j6
  ("minimal_hexaicosary",alphabet_mode="minimal"),j6(
  "pentaicosary_escape",alphabet_mode="pentaicosesc"),j6(
  "icositetradary_escape",alphabet_mode="icositetresc"),j6(
  "icositridary_escape",alphabet_mode="icositriesc"),j6(
  "icosididary_escape",alphabet_mode="icosididesc"),j6(
  "icosihenary_escape",alphabet_mode="icosihenesc"),j6(
  "icosary_escape",alphabet_mode="icosaesc"),j6(
  "enneadecary_escape",alphabet_mode="enneaesc"),j6(
  "octodecary_escape",alphabet_mode="octaesc"),j6(
  "heptadecary_escape",alphabet_mode="heptaesc"),j6(
  "hexadecary_escape",alphabet_mode="hexaesc"),j6(
  "pentadecary_escape",alphabet_mode="pentaesc"),j6(
  "tetradecary_escape",alphabet_mode="tetraesc"),j6(
  "tridecary_escape",alphabet_mode="triesc"),j6(
  "duodecary_escape",alphabet_mode="duoesc"),j6(
  "undecary_escape",alphabet_mode="unesc"),j6("nonary_escape",
  alphabet_mode="nonesc"),j6("octonary_escape",alphabet_mode=
  "octesc"),j6("septenary_escape",alphabet_mode="septesc"),
  j6("senary_escape",alphabet_mode="senesc"),j6(
  "quinary_escape",alphabet_mode="quinesc"),j6(
  "quaternary_escape",alphabet_mode="quatesc"),j6(
  "ternary_escape",alphabet_mode="ternesc"),j6("decimal_escape",
  alphabet_mode="descesc"),j6("decimal_entity",alphabet_mode=
  "dent"),j6("binary_escape",alphabet_mode="binesc"),j6
  ("hex_escape",alphabet_mode="hexesc"),j6("octal_escape",
  alphabet_mode="octalesc"),j6("shell_escape",alphabet_mode=
  "shellesc"),j6("regex_escape",alphabet_mode="regexesc"),
  j6("js_escape",alphabet_mode="jsesc"),j6("css_escape"
  ,alphabet_mode="cssesc"),j6("html_entity",alphabet_mode="hent"
  ),j6("chr_printable",alphabet_mode="chrprint"),j6(
  "checksum_double_sha256",alphabet_mode="check"),j6("lf",
  line_mode="lf"),j6("longer_label",label_mode="longer"),
  j6("no_header_footer",container_mode="no_header_footer"),
  j6("header_footer_excluded",container_mode=
  "header_footer_excluded"),j6("crlfs_excluded",container_mode=
  "crlfs_excluded"),j6("container_excluded",container_mode=
  "data_only"),j6("data_8bit",data_mode="byte8"),j6(
  "data_utf8_newline",data_mode="utf8"),j6("data_dictionary",
  data_mode="dictionary"),j6("reversed",list(reversed(ids))),
  j6("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),j6("hapax_removed",[x for x in ids if x not in hapax]),
  j6("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  ik.append(j6(f"cap_{cap_k}_overflow",kN(
   cap_k)))
 half=n//2
 sE=[j6("first_half",ids[:half]),j6("second_half",
  ids[half:]),j6("even_positions",ids[1::2]),j6(
  "odd_positions",ids[0::2])]
 if hapax:
  nn=gS(hapax)[0];pV=[x for x in ids if x!=nn]
 else:
  pV=list(ids)
 rY=[]
 for x in ids:
  rY.append(x)
  if x in hapax:
   rY.append(x)
 jV=[j6("drop_one_hapax_type",pV),j6(
  "duplicate_hapax",rY)]
 variants=(tuple(ik),tuple(sE),tuple(jV))
 sgt=s1(freq)if n else{"h":0.0,"p0":0.0}
 rf=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mk(freq)[0];katz_h=hJ(freq)[0];jm_h=k7(jm_qs(freqs))
 kn_h,mkn_h,_=lJ(freq);wb_h,oS,_=mF(freq)
 r5,q5,sd_b=d6(ids);huff_l=ratio(lE,n)
 oA=ratio(gm,n);r8=float(m5(v))if v>1 else 0.0
 iJ=(fN(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qu,n)
 lz_c=len(lP(ids)["phrases"]);sp=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sK=ratio(sum(ppm["escape_counts"].values()),n)
 r5=[("hexaicosary",ratio(b_lz,n)*ln2),("pentaicosary",ratio(
  ck,n)*ln2),("icositetradary",ratio(bH
  ,n)*ln2),("icositridary",ratio(cj,n)*ln2),(
  "icosididary",ratio(cO,n)*ln2),("icosihenary",ratio(
  cP,n)*ln2),("icosary",ratio(f6,n)*ln2),(
  "enneadecary",ratio(cF,n)*ln2),("octodecary",ratio(
  dv,n)*ln2),("heptadecary",ratio(cM,n)*ln2)
  ,("hexadecary",ratio(dn,n)*ln2),("pentadecary",ratio(
  cS,n)*ln2),("tetradecary",ratio(cV,n)*ln2
  ),("tridecary",ratio(eq,n)*ln2),("duodecary",ratio(
  eb,n)*ln2),("undecary",ratio(fq,n)*ln2),(
  "nonary",ratio(hV,n)*ln2),("octonary",ratio(fc,n)
  *ln2),("septenary",ratio(ep,n)*ln2),("senary",ratio(
  h8,n)*ln2),("quinary",ratio(gh,n)*ln2),(
  "quaternary",ratio(dy,n)*ln2),("ternary",ratio(
  gp,n)*ln2),("decimal",ratio(fR,n)*ln2),("binary",
  ratio(hh,n)*ln2),("hex",ratio(nH,n)*ln2),("octal",
  ratio(jJ,n)*ln2),("shell",ratio(jZ,n)*ln2),("regex",
  ratio(jN,n)*ln2),("js",ratio(qe,n)*ln2),("css",ratio(
  ng,n)*ln2),("hent",ratio(lD,n)*ln2),("uesc",ratio(
  mz,n)*ln2),("utf7",ratio(mD,n)*ln2),("puny",ratio(
  mf,n)*ln2),("pct",ratio(oi,n)*ln2),("qp",ratio(qW,
  n)*ln2),("base91",ratio(he,n)*ln2),("z85",ratio(oV,n)*
  ln2),("base45",ratio(g8,n)*ln2),("base62",ratio(ha,
  n)*ln2),("base58",ratio(g9,n)*ln2),("base85",ratio(
  hd,n)*ln2),("base16",ratio(g6,n)*ln2),("base32",
  ratio(g7,n)*ln2),("base64",ratio(hc,n)*ln2),("yenc"
  ,ratio(mH,n)*ln2),("xxe",ratio(oT,n)*ln2),("uue",ratio(
  oQ,n)*ln2),("hqx",ratio(nJ,n)*ln2),("hog",ratio(nI
  ,n)*ln2),("grp",ratio(nD,n)*ln2),("wad",ratio(oR,n)*ln2),
  ("pak",ratio(oh,n)*ln2),("zoo",ratio(o0,n)*ln2),("arc",
  ratio(mV,n)*ln2),("lha",ratio(nP,n)*ln2),("arj",ratio(
  mW,n)*ln2),("cab",ratio(m4,n)*ln2),("rar",ratio(os
  ,n)*ln2),("ar",ratio(px,n)*ln2),("cpio",ratio(kZ,n)*ln2),
  ("tar",ratio(oJ,n)*ln2),("7z",ratio(h9,n)*ln2),("zip",
  ratio(oY,n)*ln2),("zlib",ratio(mI,n)*ln2),("gzip",ratio(
  lx,n)*ln2),("xz",ratio(rx,n)*ln2),("bzip2",ratio(
  i4,n)*ln2),("lzx",ratio(n4,n)*ln2),("lznt1",ratio(
  jF,n)*ln2),("lzrw",ratio(lT,n)*ln2),("lzjb",ratio(
  lQ,n)*ln2),("lzf",ratio(nY,n)*ln2),("lzma",ratio(
  lR,n)*ln2),("lzo",ratio(n1,n)*ln2),("snappy",ratio(
  ic,n)*ln2),("lz4",ratio(nX,n)*ln2),("zstd",ratio(
  mJ,n)*ln2),("brotli",ratio(hk,n)*ln2),("deflate",
  ratio(fS,n)*ln2),("lzss",ratio(lU,n)*ln2),("lzw",
  ratio(qy(ids)["total"],n)*ln2),("lz77",ratio(lU,n)*ln2),(
  "adaptive_huffman",ratio(fO(ids),n)*ln2),("elias_delta",
  ratio(r0["totals"]["delta"],n)*ln2),("elias_gamma",ratio(r0[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(r0["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sK),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sp),(
  "huffman",huff_l*ln2),("shannon_length",oA*ln2),("fixed_length",
  r8*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sj+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  iJ*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rf),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  oS),("perks",hx(freqs,ratio(1,v))[0]),("laplace",
  hx(freqs,1.0)[0]),("jeffreys",hx(freqs,0.5)[0]),(
  "wolpert_wolf",hx(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sC(freqs)["primary"])]+r5
 mg={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 s0=sd_b/ln2;entropy_comp=[]
 for label,val in r5:
  val_b=val if label in mg else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,s0)),r12(ratio(val_b-per_token,s0))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in q5]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pP=nh=rT=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pP+=ratio(count,v)
  nh+=ratio(k*count,n)
  nB=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rT+=nB
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qt=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qt
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pP),r12(nh),r12(nB),r12(rT),r12(qt),r12
   (cum_lz),r12(sx([occ_lengths[i]for i in idx])),r12(sx([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rT+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sx([occ_lengths[i
  ]for i in gt_idx])),r12(sx([first_pos[x]for x in gt]))))
 ne=(h_bits,per_token)
 hy=gS(x for x,f in freq.items()if f>=3);per_id=[]
 sP,sO={},{}
 for ident in hy:
  f=freq[ident];p=ratio(f,n);oy= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sF=list(ids);sF.remove(ident)
  rq=[x for x in ids if x!=ident]
  def leave(seq):
   rb=jq(seq)
   hb=(dx(rb)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(do(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,ne):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qL=leave(sF);typ,rp=leave(rq)
  sP[ident]=rp[1]-ne[1];sO[ident]=qL[1]-ne[1]
  kH=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(oy),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kH),r12(ratio(kH,b_lz)))+occ+typ)
 if hy:
  mY=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rJ=[gS(x for x in hy if test(sP[x]))for
   test in mY]
  nq=sorted(hy,key=lambda x:(-freq[x],repr(x)))
  pW=sorted(hy,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sP[x]),r12(sO[x])
    )
  eligible=(len(hy),stats4([sP[x]for x in hy]),
   stats4([sO[x]for x in hy]),[(len(bd),bd)for bd in
   rJ],[entry(x)for x in nq[:10]],[entry(x)for x in pW[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(n9(vals)),r12(sJ(vals))]
  bands={"above_mean":gS(x for x,f in freq.items()if f*v>n),
   "at_mean":gS(x for x,f in freq.items()if f*v==n),
   "below_mean":gS(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"hexaicosary":cN,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mw(ids):
 freq=jq(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def nl():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jb():
 out=[]
 for text in nl():
  out+=re.findall(r"analyze_results identifier-hexaicosary-escape",text,
   flags=re.IGNORECASE)
 return out
def ea():
 return sum(len(re.findall(r"identifier-hexaicosary-escape",t,flags=re.
  IGNORECASE))for t in nl())
def test_analyze_results_identifier_hexaicosary_escape_total():
 ids=cR();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_hexaicosary_escape_maximum():
 ids=cR()
 assert max(jq(ids).values())==EXPECTED_MAX_FREQUENCY
 assert g5(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_hexaicosary_escape_minimum():
 ids=cR()
 assert min(jq(ids).values())==EXPECTED_MIN_FREQUENCY
 assert g5(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_hexaicosary_escape_plugin():
 sM=bY(cR())
 assert sM["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_hexaicosary_escape_primary():
 sM=bY(cR())
 assert sM["hexaicosary"]==EXPECTED_HEXAICOSARY
 assert sM["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HEXAICOSARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","z_chars",
  "hexaicosary_digit_chars","backslash_chars","pentaicosary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==26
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HEXAICOSARY[1])==105
 assert EXPECTED_HEXAICOSARY[1][0][0]=="hexaicosary"
 assert EXPECTED_HEXAICOSARY[1][1][0]=="pentaicosary"
 assert EXPECTED_HEXAICOSARY[1][2][0]=="icositetradary"
 assert EXPECTED_HEXAICOSARY[1][3][0]=="icositridary"
 assert EXPECTED_HEXAICOSARY[1][4][0]=="icosididary"
 assert EXPECTED_HEXAICOSARY[1][5][0]=="icosihenary"
 assert EXPECTED_HEXAICOSARY[1][6][0]=="icosary"
 assert EXPECTED_HEXAICOSARY[1][7][0]=="enneadecary"
 assert EXPECTED_HEXAICOSARY[1][8][0]=="octodecary"
 assert EXPECTED_HEXAICOSARY[1][9][0]=="heptadecary"
 assert EXPECTED_HEXAICOSARY[1][10][0]=="hexadecary"
 assert EXPECTED_HEXAICOSARY[1][11][0]=="pentadecary"
 assert EXPECTED_HEXAICOSARY[1][12][0]=="tetradecary"
 assert EXPECTED_HEXAICOSARY[1][13][0]=="tridecary"
 assert EXPECTED_HEXAICOSARY[1][14][0]=="duodecary"
 assert EXPECTED_HEXAICOSARY[1][15][0]=="undecary"
 assert EXPECTED_HEXAICOSARY[1][16][0]=="nonary"
 assert EXPECTED_HEXAICOSARY[1][17][0]=="octonary"
 assert EXPECTED_HEXAICOSARY[1][18][0]=="septenary"
 assert EXPECTED_HEXAICOSARY[1][19][0]=="senary"
 assert EXPECTED_HEXAICOSARY[1][20][0]=="quinary"
 assert EXPECTED_HEXAICOSARY[1][21][0]=="quaternary"
 assert EXPECTED_HEXAICOSARY[1][22][0]=="ternary"
 assert EXPECTED_HEXAICOSARY[1][23][0]=="decimal"
 assert EXPECTED_HEXAICOSARY[1][24][0]=="binary"
 assert EXPECTED_HEXAICOSARY[1][25][0]=="hex"
 assert EXPECTED_HEXAICOSARY[1][26][0]=="octal"
 assert EXPECTED_HEXAICOSARY[1][27][0]=="shell"
 assert EXPECTED_HEXAICOSARY[1][28][0]=="regex"
 assert EXPECTED_HEXAICOSARY[1][29][0]=="js"
 assert EXPECTED_HEXAICOSARY[1][30][0]=="css"
 assert EXPECTED_HEXAICOSARY[1][31][0]=="hent"
 assert EXPECTED_HEXAICOSARY[1][32][0]=="uesc"
 assert EXPECTED_HEXAICOSARY[1][33][0]=="utf7"
 assert EXPECTED_HEXAICOSARY[1][34][0]=="puny"
 assert EXPECTED_HEXAICOSARY[1][35][0]=="pct"
 assert EXPECTED_HEXAICOSARY[1][36][0]=="qp"
 assert EXPECTED_HEXAICOSARY[1][37][0]=="base91"
 assert EXPECTED_HEXAICOSARY[1][38][0]=="z85"
 assert EXPECTED_HEXAICOSARY[1][39][0]=="base45"
 assert EXPECTED_HEXAICOSARY[1][40][0]=="base62"
 assert EXPECTED_HEXAICOSARY[1][41][0]=="base58"
 assert EXPECTED_HEXAICOSARY[1][42][0]=="base85"
 assert EXPECTED_HEXAICOSARY[1][43][0]=="base16"
 assert EXPECTED_HEXAICOSARY[1][44][0]=="base32"
 assert EXPECTED_HEXAICOSARY[1][45][0]=="base64"
 assert EXPECTED_HEXAICOSARY[1][46][0]=="yenc"
 assert EXPECTED_HEXAICOSARY[1][47][0]=="xxe"
 assert EXPECTED_HEXAICOSARY[1][48][0]=="uue"
 assert EXPECTED_HEXAICOSARY[1][49][0]=="hqx"
 assert EXPECTED_HEXAICOSARY[1][50][0]=="hog"
 assert EXPECTED_HEXAICOSARY[1][51][0]=="grp"
 assert EXPECTED_HEXAICOSARY[1][52][0]=="wad"
 assert EXPECTED_HEXAICOSARY[1][53][0]=="pak"
 assert EXPECTED_HEXAICOSARY[1][54][0]=="zoo"
 assert EXPECTED_HEXAICOSARY[1][55][0]=="arc"
 assert EXPECTED_HEXAICOSARY[1][56][0]=="lha"
 assert EXPECTED_HEXAICOSARY[1][57][0]=="arj"
 assert EXPECTED_HEXAICOSARY[1][58][0]=="cab"
 assert EXPECTED_HEXAICOSARY[1][59][0]=="rar"
 assert EXPECTED_HEXAICOSARY[1][60][0]=="ar"
 assert EXPECTED_HEXAICOSARY[1][61][0]=="cpio"
 assert EXPECTED_HEXAICOSARY[1][62][0]=="tar"
 assert EXPECTED_HEXAICOSARY[1][63][0]=="7z"
 assert EXPECTED_HEXAICOSARY[1][64][0]=="zip"
 assert EXPECTED_HEXAICOSARY[1][65][0]=="zlib"
 assert EXPECTED_HEXAICOSARY[1][66][0]=="gzip";assert prim[42][22][7][0]=="z_count"
 assert prim[42][22][8][0]=="hexaicosary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="pentaicosary_digit_count"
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
 assert EXPECTED_HEXAICOSARY[1][67][0]=="xz"
 for row in EXPECTED_HEXAICOSARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HEXAICOSARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_hexaicosary_escape_prefix():
 rows=EXPECTED_HEXAICOSARY[3];prim=EXPECTED_HEXAICOSARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_hexaicosary_escape_variants():
 sM=bY(cR())
 assert sM["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==55
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_hexaicosary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hexaicosary_escape_comp():
 sM=bY(cR())
 assert sM["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==138
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["hexaicosary",
  "pentaicosary","icositetradary","icositridary","icosididary",
  "icosihenary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sM["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sM["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_hexaicosary_escape_spectrum():
 sM=bY(cR())
 assert sM["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_hexaicosary_escape_eligible():
 sM=bY(cR())
 assert sM["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_hexaicosary_escape_elig_ids():
 pB=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pB+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pB)==EXPECTED_ELIGIBLE[0]
 assert len(set(pB))==len(pB);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pB);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hexaicosary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pD=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pD==sorted(pD)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_hexaicosary_escape_summary():
 sM=bY(cR())
 assert sM["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_hexaicosary_escape_bands():
 sM=bY(cR())
 assert sM["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_hexaicosary_escape_top_shares():
 ids=cR();assert mw(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_hexaicosary_escape_top10():
 freq=jq(cR())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_hexaicosary_escape_bottom10():
 freq=jq(cR())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_hexaicosary_escape_dist():
 freq=jq(cR())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_hexaicosary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rX(1)+gamma)<1e-9
 assert abs(ro(1)-math.pi**2/6)<1e-9;assert e9(5)=="00101"
 assert e5(5)=="01101";assert fd(4)=="101000"
 assert b4(1)==[0];assert b4(2)==[1]
 assert b4(3)==[0,0];assert b4(4)==[1,0]
 assert d0(0)==8
 assert bM(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,
  0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ),0,0),[])
 assert bM(b"\x00","primary",64,b"\r\n")[0]==b"\\z00"
 assert bM(b"Hello","primary",64,b"\r\n")[0]==b"\\z2K\\z3N\\z44"b"\\z44\\z47"
 assert bM(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\z00\\z9L"
 assert bM(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\z0\\z1\\zA\\z9L"
 assert bM(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]==b"\\y00\\yA5"
 assert a4(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a4(b"\\yA6\r\n","pentaicosesc",64,b"\r\n",[
  4])is None
 assert bM(b"\x00\xff","icositetresc",64,b"\r\n")[0]==b"\\k00\\kAF"
 assert a4(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a4(b"\\kB0\r\n","icositetresc",64,b"\r\n",[
  4])is None
 assert bM(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert a4(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a4(b"\\gB3\r\n","icositriesc",64,b"\r\n",[4
  ])is None
 assert bM(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert a4(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a4(b"\\vBE\r\n","icosididesc",64,b"\r\n",[4
  ])is None
 assert bM(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert a4(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a4(b"\\wC4\r\n","icosihenesc",64,b"\r\n",[4
  ])is None
 assert bM(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert a4(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a4(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert bM(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert a4(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a4(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert bM(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert a4(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert a4(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bM(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert a4(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a4(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert bM(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert a4(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert a4(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bM(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert a4(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a4(b"\\p121\r\n","pentaesc",64,b"\r\n",[5])is None
 assert bM(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert a4(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a4(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert bM(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert a4(b"\\t000\\t168\r\n","triesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a4(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bM(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bM(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bM(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bM(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bM(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bM(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bM(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\z3E\\z00"
 assert a4(b"\\z00\r\n","primary",64,b"\r\n",[4])==b"\x00"
 assert a4(b"\\z2K\\z3N\r\n","primary",64,b"\r\n",[
  8])==b"He"
 assert a4(b"\\z9L\r\n","primary",64,b"\r\n",[4])==b"\xff"
 assert a4(b"\\z0a\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0b\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0c\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0d\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0e\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0f\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0g\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0h\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0i\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0j\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0k\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0l\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0m\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0n\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0o\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0p\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z9M\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\zPP\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\z0Q\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert a4(b"z00\r\n","primary",64,b"\r\n",[3])is None
 assert a4(b"\\z0\r\n","primary",64,b"\r\n",[3])is None
 assert a4(b"\\z0\\z1\\zA\\z9L\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert a4(b"\\z00\r\n","minimal",64,b"\r\n",[4])is None
 assert a4(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a4(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert a4(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert a4(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert a4(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a4(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert a4(b"\\8000\\8377\r\n","octesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a4(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert a4(b"\\7000\\7513\r\n","septesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a4(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert a4(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert a4(b"\\t100111\r\n","ternesc",64,b"\r\n",[8
  ])is None
 assert bM(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert a4(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bM(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert a4(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert a4(b"Hi&<>$'\\z3E\\z00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert a4(b"\\z00 \r\n","primary",64,b"\r\n",[5])is None
 assert a4(b"\\z00\t\r\n","primary",64,b"\r\n",[5])is None
 assert a4(b"\xff\\n00\r\n","primary",64,b"\r\n",[5
  ])is None
 m6=bM(b"foob","check",64,b"\r\n")
 qY=a4(m6[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in m6[3]])
 assert qY[:4]==b"foob";assert len(qY)==8
 single=do(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hexaicosary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hexaicosary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("z_count",single["data_bytes"])
 assert single["fields"][8]==("hexaicosary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("pentaicosary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=do(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=do(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qo=do([f"x{i}"for i in range(70)]);assert qo["chunks"]==1
 assert qo["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"pentaicosesc"},{"alphabet_mode":"icositetresc"},{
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
  assert do(seq,**kw)["decode_ok"]is True,kw
 assert h5(seq)["decode_ok"]is True
 assert en(seq)["decode_ok"]is True
 assert ii(seq)["decode_ok"]is True
 assert mo(seq)["decode_ok"]is True
 assert mh(seq)["decode_ok"]is True;assert si(seq)["decode_ok"]is True
 assert pN(seq)["decode_ok"]is True;assert nF(seq)["decode_ok"]is True
 assert on(seq)["decode_ok"]is True;assert qS(seq)["decode_ok"]is True
 assert iV(seq)["decode_ok"]is True;assert ry(seq)["decode_ok"]is True
 assert iQ(seq)["decode_ok"]is True
 assert iQ(seq)["decode_ok"]is True
 assert iS(seq)["decode_ok"]is True;assert ru(seq)["decode_ok"]is True
 assert qR(seq)["decode_ok"]is True;assert py(seq)["decode_ok"]is True
 assert pz(seq)["decode_ok"]is True;assert pF(seq)["decode_ok"]is True
 assert qX(seq)["decode_ok"]is True;assert rI(seq)["decode_ok"]is True
 assert nf(seq)["decode_ok"]is True
 assert jX(seq)["decode_ok"]is True;assert rz(seq)["decode_ok"]is True
 assert oZ(seq)["decode_ok"]is True;assert nE(seq)["decode_ok"]is True
 assert tk(seq)["decode_ok"]is True;assert kM(seq)["decode_ok"]is True
 assert qz(seq)["decode_ok"]is True;assert lS(seq)["decode_ok"]is True
 assert nZ(seq)["decode_ok"]is True;assert qv(seq)["decode_ok"]is True
 assert n0(seq)["decode_ok"]is True;assert qx(seq)["decode_ok"]is True
 assert j2(seq)["decode_ok"]is True;assert qr(seq)["decode_ok"]is True
 assert o1(seq)["decode_ok"]is True
 assert i3(seq)["decode_ok"]is True
 assert hw(seq)["decode_ok"]is True
 assert n3(seq)["decode_ok"]is True;assert rH(seq)["decode_ok"]is True
 assert fO(seq)==rH(seq)["total"];empty=bY([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["hexaicosary"][3]==()
 q1=bY(["a"]*20);assert q1["eligible"][0]==1
 assert q1["plugin"][0]==0.0;assert q1["primary"]>0.0
 oa=["a","b","a","c","a","b"];mixed=bY(oa)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sI(seq)["decode_ok"]is True
 assert jt(seq)["decode_ok"]is True
 assert oI(seq)["decode_ok"]is True;assert oq(seq)["decode_ok"]is True
 assert k4(seq)["decode_ok"]is True;assert qy(seq)["decode_ok"]is True
def test_analyze_results_identifier_hexaicosary_escape_first_last():
 ids=cR();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jb()==EXPECTED_DOC_ANCHORS
 assert ea()==EXPECTED_DOC_OCCURRENCES
