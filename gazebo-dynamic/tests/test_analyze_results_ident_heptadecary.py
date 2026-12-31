"""Static parity contract (#9044): scripts/analyze_results.py identifier-heptadecary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_heptadecary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_heptadecary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HEPTADECARY,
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
def co():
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
def iQ(ids):
 return Counter(ids)
def gw(ids,target):
 return sorted(x for x,f in iQ(ids).items()if f==target)
def nz(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def rS(vals):
 return sum(vals)/len(vals)if vals else 0.0
def r5(vals):
 if not vals:
  return 0.0
 mu=rS(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(rS(vals)),r12(nz(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def cV(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rm(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def qM(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def rX(freqs,n=None,v=None,js=None,nk=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nk is None:
  nk=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nk):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rm(big_a+1)-sum(((f+a)/big_a)*rm(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);rO=rows[0]if rows else None
 for r in rows:
  if rO is None or r["w"]>rO["w"]:
   rO=r
 return{"rows":rows,"primary":primary,"map":rO,"n":n,"v":v}
hI=0.5772156649015328606
def cO(k):
 px=sum(1/j for j in range(1,k));psi_k= -hI+px
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 pC=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*pC
def cS(freq):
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
def dw(ids):
 freq=iQ(ids);n,v=len(ids),len(freq)
 ku=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jf=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in ku],[(label,0.0)for label in
   jf],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=cV(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 r1=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+cO(f))for f in freq.
  values())
 o7=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=o7*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  pO=0.0
  for ident,f in freq.items():
   se=dict(freq);se[ident]-=1;pO+=(f/n)*cV(se)
  na=n*h-(n-1)*pO
 else:
  na=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 ru=[("miller_madow",h+corr),("panzeri_treves",r1),(
  "grassberger",grassberger),("hausser_strimmer",cS(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",na)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sl=sum(1 for f in freq.values()if f>10)
 rj=sum(1 for f in freq.values()if 2<=f<=10)
 ka=(sl+rj/theta if theta>0 else float(v))
 if o7>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/o7*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/o7+v1/o7*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 iT=(v/o7 if o7>0 else float(v))
 qw=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",ka),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  iT),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return ru,qw,sd_b
def gV(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rm(big_a+1)-sum(((f+beta)/big_a)*rm(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def fW(freqs,sf):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sf>=1:
  return 0.0
 return-sum((1-sf)*(f/n)*math.log((1-sf)*(f/n))for f in freqs)
def sG(freqs,sf,split):
 base=fW(freqs,sf)
 if sf>0 and split>0:
  return base+sf*math.log(split/sf)
 return base
def lY(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sf=v1/(n+v1)if n+v1>0 else 0.0
 return(fW(freqs,sf),sG(freqs,sf,v1),sf)
def kx(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def iA(ps,qs):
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
def kn_qs(freqs,pf=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pf*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pf,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fE(freq):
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
 _,_,_,_,c1,c2,c3=fE(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def k1(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kx(qs),kx(qms),lam
def g7(freq):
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
def k0(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kx(jm_qs(freqs)),g7(freq))
def pE(freq,n7=5,pf=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>n7 for f in freqs];rk=n if n_q is None else n_q
 qs=[(f-pf)/rk if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sf=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sq=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sf/sq if sq else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kx(qs),"alpha":alpha,"r":sf,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def g6(freq):
 raw=pE(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,n7=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>n7 for f in freqs];rk=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rk if s and rk else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kx(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def lH(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def eL(freq,kmax=10,qS=False,use_z=True,jq=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 p8=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(p8):
  q=p8[idx-1]if idx else 0;t=(p8[idx+1]if idx+1<len(p8)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in p8 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jq is not None:
  b=jq;a=rS([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if qS else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=rS(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def nW(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def so(freq,kmax=10,qS=False,use_z=True,jq=None,
 sf=None,pf="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=eL(freq,kmax=kmax,qS=
  qS,use_z=use_z,jq=jq)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sf is None else sf
 def pu(k):
  if pf=="none":
   return float(k)
  if pf=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return nW(k,b)
 fstars=[pu(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kx(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jn(freq):
 raw=so(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def cT(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def g5(sH):
 items=sorted(sH.items())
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
def bC(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hy(freq):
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
def dI(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=g5(freq);h_bits=cV(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fd(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mq(x):
 return math.ceil(math.log2(x))if x>1 else 0
def k7(seq):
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
def rK(seq,lX=None):
 parse=k7(seq);v=(len(set(seq))if lX is None else lX)
 literal=mq(max(v,1))
 bits=sum(mq(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mq(max(parse["dict_size"],1))
 return parse,float(bits)
def rL(seq):
 n=len(seq);freq=iQ(seq)
 h_bits=(cV(freq)/math.log(2)if n else 0.0);parse,bits=rK(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def lN(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jl(seq):
 sent="__sentinel__";r7=set(seq)
 while sent in r7:
  sent+="_"
 return sent
def hD(ranks):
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
def bT(ranks):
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
def lv(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sk(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bD(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def o0(seq,fM="first",p2=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=lN)
 if fM=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=bT([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jl(seq);ext=seq+[sent]
  if fM=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hD([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sk(last)
 if p2 is not None:
  hj=list(p2)
 elif sent is not None:
  hj=[sent]+alphabet
 else:
  hj=alphabet
 mtf=lv(last,hj)
 h_mtf_bits=bD(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bD(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 mz=[];idx=primary_index
 for _ in range(m):
  mz.append(last[idx]);idx=lf[idx]
 sd=mz[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sd==ext,}
def qi(seq,ny=2,method="C",lU=True,pZ=None):
 seq=list(seq);n=len(seq);sC=len(set(seq))
 sD=(sC if pZ is None else pZ)
 contexts={o:{}for o in range(ny+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;i9=None
  for order in range(ny,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rg=contexts[order].get(ctx)
   if not rg:
    escape_counts[order]+=1
    continue
   total=sum(rg.values());distinct=len(rg);c=rg.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;i9=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if i9 is None:
   i9= -1;prob*=(1/sD if sD>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(i9)
  if lU or i9<0:
   top=ny
  else:
   top=i9
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rg=contexts[order].setdefault(ctx,Counter());rg[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nl(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pa(seq,nx=2,alpha=0.5,prior=0.5,j4=None):
 seq=list(seq);n=len(seq);sC=len(set(seq))
 sB=(sC if j4 is None else j4);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def rW(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nx,t)+1)]
  for ctx in path:
   rW(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*sB)if sB>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jg=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if sB>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*sB))
  mt=None;ms=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nx:
    new_pw=node["log_pe"]
   else:
    if mt is not None:
     node["sum_child"]+=(ms-mt)
    new_pw=nl(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mt,ms=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jg;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def p5(node,depth,nx=2,prior=0.5):
 if depth==nx:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jd(seq,tie="min_repr",kl="overlap",n7=2,cap=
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
  if kl=="nonoverlap":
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
  if best<n7:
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
def fm(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fm(a,rules)+fm(b,rules)
def eI(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jd(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mq(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pj(seq,alpha0=0.5,n7=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def nC(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[nC(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  bU=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=n7 and(not guard or bU>st["tc"][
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
def nM(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gi(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def oC(freq,m,alloc="primary"):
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
def nO(seq,m=None,alloc="primary",es="asc",ry=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=iQ(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if es=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gi(freq)
 q=oC(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nE=(list(range(n))if ry else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nE:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;e_count=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*e_count+math.log2(x_final)
 else:
  total_bits=float(8*(e_count+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qF=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qF[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qF[slot]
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
 pp=list(reversed(seq))if ry else list(seq)
 decode_ok=bool(ok and decoded==pp)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":e_count,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":e_count-len
  (stack),"decoded":decoded}
def gj(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def n5(seq,table_l=None,alloc="primary",es="asc",
 ry=False,end_state=None,hB=None,spread=2654435761):
 seq=list(seq);freq=iQ(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if es=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gi(freq)
 q=oC(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gj(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nE=(list(range(n))if ry else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nE:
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
 initial=cur;e_count=sum(nb_by_pos)
 if hB is None:
  hB=r_bits
 total_bits=float(hB+e_count)if n else 0.0;stack=list(emitted)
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
 pp=list(reversed(seq))if ry else list(seq)
 decode_ok=bool(ok and decoded==pp and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":e_count,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":e_count if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fw(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fv(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fw(m)
 return q+1+(b-1 if rem<cutoff else b)
def dG(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fw(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def fJ(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gi(freq)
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
def iS(ids,nN="freq_desc",rx=None,unary="zeros_one"):
 ids=list(ids);freq=iQ(ids);order=fJ(ids,freq,nN)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rx is not None:
  m_star=rx
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fv(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fv(r,m_star)for r in occ_ranks]
 codewords={x:dG(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fw(m_star);ok=True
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
def dD(v):
 return 2*(v.bit_length()-1)+1
def dC(v):
 fl=v.bit_length()-1
 return dD(fl+1)+fl
def dE(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fq(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def eB(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def ex(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return eB(fl+1)+suffix
def eF(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def bV(v):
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
def eO(v):
 return"0"*(v-1)+"1"
hH=(("delta",ex,dC),("gamma",
 eB,dD),("omega",eF,dE)
 ,("fibonacci",bV,fq),("unary",eO,
 lambda v:v))
def eZ(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def eY(bits,pos):
 head,pos=eZ(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def e0(bits,pos):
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
dP={"delta":eY,"gamma":eZ,"omega":
 e0}
def kr(ids,nN="freq_desc",offset=0):
 ids=list(ids);freq=iQ(ids);order=fJ(ids,freq,nN)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in hH:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=dP[label](bits,pos)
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
def lC(freq,limit=10,nc=False,qI=False,
 eC=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mq(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gi(freq);rank={x:i for i,x in enumerate(asc)}
 def sr(x):
  return-rank[x]if qI else rank[x]
 ss=[(freq[x],0,sr(x),x)for x in asc]
 ss.sort(key=lambda t:(t[0],t[1],t[2]))
 if eC:
  queue=sorted(ss,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(ss)
 for _level in range(used,1,-1):
  qd=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qd.append((a[0]+b[0],1,len(qd),(a,b)))
  merged=ss+qd
  merged.sort(key=lambda t:(t[0],-t[1]if nc else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def r4(ids,limit=10,**kw):
 ids=list(ids);freq=iQ(ids)
 lengths,feasible,used=lC(freq,limit,**kw);codewords={}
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
os="\uffffNYT"
def oB(counts,distinct,lx,iX,fz):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fz is not None:
   weight=counts.get(x,0)+(fz or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if iX:
  heap.append((lx,0,os,len(distinct),("leaf",os)))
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
def jI(seq,bitstring,distinct,width,kY,lx,
 lG,fz):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rD=(lG or fz is not None or len(counts)<v)
  root,_paths,q2=oB(counts,distinct,lx,rD,
   fz)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==os:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(kY):
    return False,pos,len(bitstring)-pos
   symbol=kY[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def q4(seq,lx=1.0,lG=False,iY="id_asc",
 jx=False,fV=False,fz=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jx:
  width=mq(v+1)
 else:
  width=mq(v)
 if iY=="first":
  kY=[]
  for x in seq:
   if x not in kY:
    kY.append(x)
 else:
  kY=list(distinct)
 pB={x:i for i,x in enumerate(kY)};counts={};rows=[];mm=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jh=x in counts;gQ=counts.get(x,0)
  if fV:
   counts[x]=gQ+1
  rD=(lG or fz is not None or len(counts)<v)
  _root,paths,q2=oB(counts,distinct,lx,rD,
   fz)
  if jh:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fz is not None or jh or fV:
   code=paths[x]
   if jh:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   p7=paths[os];fixed=format(pB[x],"b").zfill(width)if width else""
   code=p7+fixed;split[0]+=len(p7);split[1]+=width
  if not jh:
   first_bits[x]=len(code)
  cum+=len(code);mm.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jh,gQ,code,len(code),cum))
  if not fV:
   counts[x]=gQ+1
 bitstring="".join(mm)
 fy=(lG or fz is not None or len(counts)<v)
 _root,final_paths,final_depths=oB(counts,distinct,lx,
  fy,fz)
 if fV:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=jI(seq,bitstring,distinct,width,
   kY,lx,lG,fz)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fe(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mq(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;rB=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,os,v,nyt))
  rB(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);o4=c1 or c2
   if o4:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    o4))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def jU(seq,i,window,max_len,overlap,ju):
 n=len(seq);oY,best_d=0,0;rQ=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=rQ if overlap else min(rQ,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>oY or(ju and ell==oY and ell>0):
   oY,best_d=ell,d
   if oY==rQ and not ju:
    break
 return oY,best_d
def ns(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,ju=False,g8=True,lr=True,fC=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mq(v)if v>1 else 0;k5=(1 if g8 else 0)+width
 mF=mq(window)if window>1 else 0
 pG=mq(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,q1=jU(seq,i+1,window,max_len,overlap,ju
    )
   if pm>=ell+1:
    gX=True
  if gX:
   charge=k5;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lr else 0)+mF+pG);cum+=charge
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
def gc(seq,order):
 freq=iQ(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gi(freq)
def le(codes,initial,offset=0,cap=None,o2=None,lt=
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
  out.extend(cur);skip=(lt is not None and len(prev)>=lt)
  if not skip:
   if cap is not None and o2=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and o2=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def pV(seq,order="sorted",offset=0,cap=None,o2=None,
 lt=None,lZ="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gc(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lt is not None and len(w)>=lt:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and o2=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and o2=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,q3,rV in raw:
  if lZ=="fixed_final":
   width=mq(max(2,final_size))
  elif lZ=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mq(vv))
  elif lZ=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mq(rV+1))
  else:
   width=max(1,mq(rV))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,rV),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,rV))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=le([e[2]for e in emissions],initial,offset=offset,cap=cap,
  o2=o2,lt=lt)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bv(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);lV=limit if feasible else mq(m)
 order={x:i for i,x in enumerate(alphabet)}
 ss=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(ss)
 for _level in range(lV,1,-1):
  qd=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qd.append((a[0]+b[0],1,len(qd),(a,b)))
  queue=sorted(ss+qd,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def jL(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def gU(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,ju=False,header_mode="primary",iD=4,pX=15,
 pt=False,kL=False,o3=False,ha=False,
 cl=None):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ha:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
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
 if o3:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bv(freq,alphabet,pX)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=jL(lengths,alphabet)
  pM={x:codes[x]for x in ll_alphabet if x in codes}
  kq={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pt:
   w_ll=mq(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bv(ll_freq,ll_alphabet,pX)
  if kL:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bv(dist_freq,dist_alphabet,pX)
  pM=jL(ll_lengths,ll_alphabet)
  kq=jL(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif o3:
  header=3+iD*len(alphabet)
 else:
  k6=(len(ll_alphabet)if cl is None else
   cl)
  header=(3+iD*k6+iD*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;j5=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   j5.append(pM[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);j5.append(pM[("len",ell)])
   j5.append(kq[arg])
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
 j5.append(pM[("eob",)]);bits="".join(j5)
 rev_ll={c:x for x,c in pM.items()}
 qu={c:x for x,c in kq.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qu),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qu:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qu[hit_d]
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
def c7(seq,pos,fr,mode):
 if mode=="single":
  return 0
 if fr:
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
  if fr:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bJ(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def it(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,ju=False,gP="primary",nS=4,iD=4
 ,header_mode="primary",pX=15,ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ha:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 gO=[];r3=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   r3.append((start,arg))
  else:
   nZ=r3[0][0]if r3 else start
   gO.append((nZ,list(r3),ell,arg));r3=[]
 if r3:
  gO.append((r3[0][0],list(r3),0,0))
 n_ctx=bJ(gP);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fr=True
 for _start,lits,_ell,_d in gO:
  for pos1,sym in lits:
   ctx=c7(seq,pos1-1,fr,gP);fr=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bv(lit_freq[c],distinct,64 if pX is
  None else pX)for c in range(n_ctx)]
 ng=[jL(lit_lengths[c],distinct)for c in range(n_ctx)]
 mw=sorted({(len(lits),ell)for _s,lits,ell,_d in gO})
 cmd_alphabet=mw+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in gO:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bv(cmd_freq,cmd_alphabet,64 if pX is
  None else pX)
 mv=jL(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(nS)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*nS;explicit=0;gM=[]
 for _s,_lits,ell,d in gO:
  if not ell:
   gM.append(None)
   continue
  if nS and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;gM.append(sym)
  if nS:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:nS]
 dist_lengths=bv(dist_freq,dist_alphabet,64 if pX
  is None else pX)
 kq=jL(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+iD*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;j5=[]
 for idx,(start,lits,ell,d)in enumerate(gO,1):
  pair=(len(lits),ell);rc=cmd_lengths[pair];j5.append(mv[pair])
  pK=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   pK.append(ln);j5.append(ng[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pg=0
  if ell:
   sym_d=gM[idx-1];pg=dist_lengths[sym_d]
   j5.append(kq[sym_d]);kj=start+len(lits)
   for j in range(ell):
    allocated[kj-1+j]+=(rc+pg)/ell
    covered_counts[seq[kj-1+j]]+=1
  charge=rc+sum(pK)+pg;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rc,
   pg,tuple(pK),sum(pK),charge,payload))
  gR=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);gR+=seq[cs-1:cs-1+ell]
  for x in set(gR):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 j5.append(mv[("eob",)]);bits="".join(j5)
 sg={c:x for x,c in mv.items()}
 sh=[{c:x for x,c in codes.items()}for codes in ng]
 qu={c:x for x,c in kq.items()}
 rP=max((len(c)for c in sg),default=0)
 rR=[max((len(c)for c in rev),default=0)for rev in sh]
 pY=max((len(c)for c in qu),default=0)
 def qn(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pe=[];ce=True
 while True:
  sym,pos2=qn(sg,pos,rP)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if gP=="single":
    ctx=0
   elif ce:
    base=0;ctx=(2*base+(len(decoded)%2)if gP=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if gP=="primary":
     ctx=base
    elif gP=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   ce=False;lit,pos2=qn(sh[ctx],pos,rR[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qn(qu,pos,pY)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pe):
     ok=False
     break
    d=pe[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if nS:
    pe=[d]+[x for x in pe if x!=d];pe=pe[:nS]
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
def jN(sH,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 sx=sum(sH.get(x,0)for x in alphabet)
 if rest<=0 or sx<=0:
  return q
 raw={x:rest*sH.get(x,0)/sx for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-sH.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oq(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,ju=False,nS=3,fse_l=4096,g9="fse",
 iD=4,header_mode="primary",pX=15,ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ha:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qC=[];r3=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   r3.append((start,arg))
  else:
   n1=r3[0][0]if r3 else start
   qC.append((n1,list(r3),ell,arg));r3=[]
 if r3:
  qC.append((r3[0][0],list(r3),0,0))
 fA=[];i1=[]
 for _s,lits,_ell,_d in qC:
  for pos1,sym in lits:
   fA.append(pos1);i1.append(sym)
 lit_n=len(i1);lit_freq=Counter(i1);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=jN(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,64 if pX is
   None else pX)
  for pos1,sym in zip(fA,i1):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  iR=list(i1);fse_ok=True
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
   x=i1[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fA[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;iR=[]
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
   iR.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and iR==i1 and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qC})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qC);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qC if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qC if ell);ring=[]
 ring_hits=[0]*nS;explicit=0;repeat_n=0;lJ=[]
 for _s,_lits,ell,d in qC:
  if not ell:
   lJ.append(None)
   continue
  if nS and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  lJ.append(sym)
  if nS:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:nS]
 lA={s for s in lJ if s}
 of_alphabet=([("R",k+1)for k in range(nS)if("R",k+1)in lA
  ]+sorted((s for s in lA if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in lJ if s)
 limit=64 if pX is None else pX
 ll_lengths=bv(ll_freq,ll_alphabet,limit)
 ml_lengths=bv(ml_freq,ml_alphabet,limit)
 of_lengths=bv(of_freq,of_alphabet,limit)
 pM=jL(ll_lengths,ll_alphabet)
 p1=jL(ml_lengths,ml_alphabet)
 qa=jL(of_lengths,of_alphabet)
 cg=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+iD*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cg)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qA=0;kn=0;j5=[];iJ=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qC,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=lJ[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+iJ
  if ell:
   kj=start+ll
   for j in range(ell):
    allocated[kj-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kj-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;kn+=charge
  qA+=ll_len+ml_len+of_len;j5.append(pM[ll])
  if ell:
   j5.append(p1[ell]);j5.append(qa[of_sym])
  kh=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kh,lit_nb,ll_len,ml_len,
   of_len,charge,kn))
  gR=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gR+=seq[cs-1:cs-1+ell]
  for x in set(gR):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qA+=eob_len;j5.append(pM[("eob",)])
 bits="".join(j5);payload=lit_bits+qA
 rev_ll={c:x for x,c in pM.items()};rev_ml={c:x for x,c in p1.items()}
 rev_of={c:x for x,c in qa.items()}
 def qn(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];ni=list(iR);pos=0;ok=fse_ok;pe=[]
 while ok:
  sym,pos2=qn(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(ni):
   ok=False
   break
  decoded.extend(ni[:ll]);ni=ni[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qn(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qn(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pe):
    ok=False
    break
   d=pe[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if nS:
   pe=[d]+[x for x in pe if x!=d];pe=pe[:nS]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not ni and pos==qA==len(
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
def pP(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,ju=False,hl=16,g9="fixed",lQ=
 8,header_mode="primary",ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 width_v=max(1,mq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ha:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qC=[];r3=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   r3.append((start,arg))
  else:
   n1=r3[0][0]if r3 else start
   qC.append((n1,list(r3),ell,arg));r3=[]
 if r3:
  qC.append((r3[0][0],list(r3),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qC for _p,sym in lits)
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def mT(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kn=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qC,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*mT(ll);ml_ext=8*mT(ell-4)if ell else 0
  qb=hl if ell else 0
  charge=(lQ+ll_ext+ml_ext+qb+lit_bits);kn+=charge
  split["token"]+=lQ;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qb;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kj=start+ll;per=(lQ+ll_ext+ml_ext+qb)/ell
   for j in range(ell):
    allocated[kj-1+j]+=per;covered_counts[seq[kj-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,lQ,lit_bits,ll_ext,ml_ext,
   qb,charge,kn))
  gR=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gR+=seq[cs-1:cs-1+ell]
  for x in set(gR):
   covering_counts[x]+=1
 payload=kn;decoded=[]
 ni=[sym for _s,lits,_e,_d in qC for _p,sym in lits];ok=True
 for _start,lits,ell,d in qC:
  ll=len(lits)
  if ll>len(ni):
   ok=False
   break
  decoded.extend(ni[:ll]);ni=ni[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not ni)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jr(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,ju=False,mA="cheapest",g9="fixed",
 fG="primary",qJ="primary",ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 width_v=max(1,mq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ha:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mM=[];r3=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   r3.append((start,arg))
  else:
   if r3:
    mM.append((r3[0][0],list(r3),0,0));r3=[]
   mM.append((start,[],ell,arg))
 if r3:
  mM.append((r3[0][0],list(r3),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mM for _p,sym in lits)
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def n4(ll):
  if qJ=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def iy(ell,d):
  if mA=="copy2":
   return 24,"copy_2"
  if mA=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fG!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kn=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(mM,1):
  if lits:
   ll=len(lits);tag=8*n4(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kn+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kn))
   gR=[sym for _p,sym in lits]
  else:
   charge,label=iy(ell,d);kn+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kn))
   gR=seq[start-1:start-1+ell]
  for x in set(gR):
   covering_counts[x]+=1
 payload=kn;decoded=[]
 ni=[sym for _s,lits,_e,_d in mM for _p,sym in lits];ok=True
 for _start,lits,ell,d in mM:
  ll=len(lits)
  if ll>len(ni):
   ok=False
   break
  decoded.extend(ni[:ll]);ni=ni[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not ni)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def pU(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,ju=False,mA="cheapest",g9="fixed",
 header_mode="primary",qJ="primary",ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 width_v=max(1,mq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ha:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mM=[];r3=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   r3.append((start,arg))
  else:
   if r3:
    mM.append((r3[0][0],list(r3),0,0));r3=[]
   mM.append((start,[],ell,arg))
 if r3:
  mM.append((r3[0][0],list(r3),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mM for _p,sym in lits)
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def n4(ll):
  if qJ=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def iy(ell,d):
  if mA=="medium":
   return 24,"medium_copy"
  if mA=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 kS=0
 if header_mode!="excluded":
  kS=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kn=0
 split={"header":kS//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":kS//2}
 for idx,(start,lits,ell,d)in enumerate(mM,1):
  if lits:
   ll=len(lits);tag=8*n4(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kn+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kn))
   gR=[sym for _p,sym in lits]
  else:
   charge,label=iy(ell,d);kn+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kn))
   gR=seq[start-1:start-1+ell]
  for x in set(gR):
   covering_counts[x]+=1
 payload=kn;decoded=[]
 ni=[sym for _s,lits,_e,_d in mM for _p,sym in lits];ok=True
 for _start,lits,ell,d in mM:
  ll=len(lits)
  if ll>len(ni):
   ok=False
   break
  decoded.extend(ni[:ll]);ni=ni[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=kS+payload;ok=bool(ok and decoded==seq and not ni)
 return{"total":total,"header":kS,"preamble":kS,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def np(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,ju=False,qo=4,g9="fixed",header_mode=
 "primary",ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 width_v=max(1,mq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ha:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;kR=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kn=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];nR= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;gR=[arg]
  else:
   d=arg;pH=mq(ell)
   if qo>0 and d in ring:
    nR=ring.index(d);charge=4+pH;split["rep_match"]+=charge
   else:
    nR= -1;charge=20+pH;split["explicit_match"]+=charge
   if qo>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qo:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   gR=seq[start-1:start-1+ell]
  kn+=charge
  elements.append((idx,kind,start,ell,d,nR,charge,kn))
  for x in set(gR):
   covering_counts[x]+=1
 payload=kn;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=kR+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":kR,"preamble":kR,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def pS(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,ju=False,si=32,g9="fixed",header_mode=
 "primary",n7=8,ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 width_v=max(1,mq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ha:
   raw.append(("literal",i));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<si):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kn=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hr=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hr;split["control"]+=8;split["literal_payload"]+=hr
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   gR=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,kn+charge))
  else:
   _k,start,d,ell=item
   if ell<=n7:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gR=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,kn+charge))
  kn+=charge
  for x in set(gR):
   covering_counts[x]+=1
 payload=kn;decoded=[];ok=True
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
def no(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,ju=False,block=8,g9="fixed",header_mode=
 "primary",match_charge=16,ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 width_v=max(1,mq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ha:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rE=len(raw)
 blocks=(rE+block-1)//block if rE else 0;full_blocks=rE//block
 partial_items=rE%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kn=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iq=block if idx<=full_blocks*block else partial_items
  lq=8.0/iq if iq else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lq
   allocated[start]+=charge;gR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lq;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gR=seq[start:start+ell]
  kn+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kn if kn!=int(kn)else int(
   kn)))
  for x in set(gR):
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
def nr(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,ju=False,block=8,g9="fixed",header_mode=
 "primary",match_charge=16,ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 width_v=max(1,mq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ha:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jU(seq,i,window,max_len,overlap,ju)
  gX=ell<min_match
  if lazy and not gX and i+1<n:
   pm,_dn=jU(seq,i+1,window,max_len,overlap,ju)
   if pm>=ell+1:
    gX=True
  if gX:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rE=len(raw)
 blocks=(rE+block-1)//block if rE else 0;full_blocks=rE//block
 partial_items=rE%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kn=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iq=block if idx<=full_blocks*block else partial_items
  lq=8.0/iq if iq else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lq
   allocated[start]+=charge;gR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lq;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gR=seq[start:start+ell]
  kn+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kn if kn!=int(kn)else int(
   kn)))
  for x in set(gR):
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
def gb(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def la(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,ju=False,block=8,g9="fixed",header_mode=
 "primary",match_charge=16,ha=False,cj=None):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 width_v=max(1,mq(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if ha:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cj if cj else gb(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=jU(chunk,i,eff_w,cap,overlap,ju);gX=ell<min_match
   if lazy and not gX and i+1<len(chunk):
    lb2=cj if cj else gb(i+1)
    pm,_dn=jU(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,ju)
    if pm>=ell+1:
     gX=True
   if gX:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g9=="huffman":
  lit_lengths=bv(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 dK=[0]*len(chunks)
 for item in raw:
  dK[item[0]]+=1
 blocks=sum((c+block-1)//block for c in dK)
 full_blocks=sum(c//block for c in dK)
 partial_blocks=sum(1 for c in dK if c%block)
 partial_items=dK[-1]%block if dK else 0;o6=Counter()
 ir=[];kZ=[]
 for item in raw:
  ci=item[0];hs=o6[ci];o6[ci]+=1;bi=hs//block
  kZ.append((ci,bi))
 ip=Counter(kZ);block_starts=[];ji=set()
 for item,key in zip(raw,kZ):
  if key not in ji:
   ji.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kn=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 eH=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lq=8.0/ip[kZ[idx-1]]
  g4=(16.0/dK[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lq+g4;allocated[start]+=charge
   gR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lq+g4
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gR=seq[start:start+ell]
  eH[ci]+=base;kn+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),kn if kn!=int(kn)else
   int(kn)))
  for x in set(gR):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  q7=(dK[ci]+block-1)//block
  eH[ci]+=8*q7+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),dK[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),eH[ci])for ci in range(len(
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
def mb(of,ring,je):
 if je and of in ring:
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
 if je:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def pW(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,ju=False,je=True,g9=
 "huffman",header_mode="primary",kD=0,ha=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 pB={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mq(v))if v>1 else 1
 j7=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(j7):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if ha:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pB[block[i]],None
     ))
    i+=1
    continue
   ell,d=jU(block,i,window,max_len,overlap,ju)
   gX=ell<min_match
   if lazy and not gX and i+1<len(block):
    pm,_dn=jU(block,i+1,window,max_len,overlap,ju)
    if pm>=ell+1:
     gX=True
   if gX:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pB[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mb(d,ring,je);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 dJ=[0]*len(j7)
 for item in raw:
  dJ[item[0]]+=1
 hf=[];eD=[];block_headers=[]
 for bi in range(len(j7)):
  items=[r for r in raw if r[0]==bi];nw=Counter(r[9]for r in items)
  pI=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=g5(nw);ll,_,_=g5(pI)
  hf.append(ml);eD.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nw)+4*len(pI))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kn=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 eG=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and g9=="fixed":
   nu=width_v
  else:
   nu=hf[bi][sym]
  iZ=eD[bi][ls]if ls is not None else 0
  kC=extra+(kD if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nu;split["length_tree"]+=iZ
  split["extra_offset"]+=kC;ik=nu+iZ+kC
  element_bases.append(ik)
  g4=(block_headers[bi]/dJ[bi]if dJ[
   bi]else 0.0)
  charge=ik+g4
  if kind=="literal":
   allocated[start]+=charge;gR=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gR=seq[start:start+ell]
  eG[bi]+=ik;kn+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),kn if kn!=int(
   kn)else int(kn)))
  for x in set(gR):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(j7):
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
     if je:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if je:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),dJ[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),eG[bi])for bi in range(len(
  j7)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(j7),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hf),"length_distinct":sum(
  len(x)for x in eD),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bK(sj):
 bits=bin(sj+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def j8(seq,block_size=4096,sy=True,sz=True,sA=True
 ,eJ=False,group_size=50,header_mode="primary",iM=
 False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq))
 j7=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];rT=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];g3=0;kn=0.0;decoded=[];ok=True
 for bi,block in enumerate(j7):
  base=bi*block_size;eu=gi(set(block));sent=jl(block)
  if eJ:
   alphabet=[sent]+eu
  else:
   alphabet=eu+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sy:
   ext=block+[sent];order=bT([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   iz=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   iz=[base+j for j in range(len(block))]
  if sz:
   mtf=lv(last,alphabet)
  else:
   mtf=[]
  rT.extend(mtf)
  dv=([ln for val,ln in sk(mtf)if val==0]if sz
   else[])
  zero_runs.extend(dv);coded=[]
  if sz:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sA:
     sj=1
     while j+sj<len(mtf)and mtf[j+sj]==0:
      sj+=1
     cover=tuple(range(j,j+sj))
     for sym in bK(sj):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sj
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;iw=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;iw=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if iM:
   width=max(1,mq(iw))if iw>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    iw)}
   lO=0
  else:
   lengths=bv(freq,list(range(iw)),20);lO=5
   qj=lengths[0]
   for sym in range(iw):
    lO+=1+2*abs(lengths[sym]-qj);qj=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(iw))
  groups= -(-len(coded)//group_size);g3+=groups;fL=3+15+groups
  iU=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  ki=sum(lengths[sym]for sym,_k,_c in coded)
  qc=(iU+fL+lO);block_headers.append(iU)
  block_overheads.append(qc);split["block_header"]+=iU
  split["selector"]+=fL;split["table_header"]+=lO
  split["coded"]+=ki
  per_block.append((bi,len(block),a_size,primary_index,len(
   dv),len(coded),groups,qc+ki))
  spread=(qc+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qc/len(coded);kn+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),kn if kn!=int(kn)else
    int(kn)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);nU=set()
   for j in cover:
    pos=iz[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;nU.add(seq[pos])
   for x in nU:
    covering_counts[x]+=1
  if sz:
   for j,v in enumerate(mtf):
    if v==0 and iz[j]is not None:
     covered_counts[seq[iz[j]]]+=1
  ss=[sym for sym,_k,_c in coded]
  if iM:
   bitstr="".join(format(sym,"b").zfill(width)for sym in ss)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=jL(lengths,list(range(iw)))
   bitstr="".join(codes[sym]for sym in ss)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=ss or consumed!=ki:
   ok=False
  if sz:
   rU=[];r3=[]
   for sym in got:
    if sym==eob:
     break
    if sA and sym in(0,1):
     r3.append(sym)
     continue
    if r3:
     sj=sum((d+1)*(1<<k)for k,d in enumerate(r3))
     rU.extend([0]*sj);r3=[]
    rU.append(0 if sym==0 else sym-1)
   if r3:
    sj=sum((d+1)*(1<<k)for k,d in enumerate(r3))
    rU.extend([0]*sj)
   lst=list(alphabet);pF=[]
   for idx in rU:
    x=lst[idx];pF.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   pF=[alphabet[sym]for sym in got if sym!=eob]
  if sy:
   starts={}
   for pos,x in enumerate(sorted(pF,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in pF:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   mz=[];idx=primary_index
   for _ in range(len(pF)):
    mz.append(pF[idx]);idx=lf[idx]
   sd=mz[::-1];mn=sd[:-1]
   if sd!=ext:
    ok=False
  else:
   mn=pF
  if mn!=block:
   ok=False
  decoded.extend(mn)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(j7),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":rT,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":g3,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dt(value):
 return 8*(-(-max(1,value.bit_length())//7))
def sI(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,ju=False,qo=4,cN=
 False,cr=True,kd="choice",container_mode=
 "primary",fB=2):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 wlit=max(1,mq(v))if v else 0
 kf=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;kn=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kf):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=jU(chunk,i,window,max_len,overlap,ju)
   gX=ell<min_match
   if lazy and not gX and i+1<m:
    pm,_dn=jU(chunk,i+1,window,max_len,overlap,ju)
    if pm>=ell+1:
     gX=True
   if gX:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];lQ=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=fB+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pH=mq(ell)
    if qo>0 and arg in ring:
     slot=ring.index(arg);charge=4+pH;tkind="rep_match"
    else:
     slot= -1;charge=20+pH;tkind="explicit_match"
    if qo>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qo:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lQ+=charge
  props=8 if(cr or ci==0)else 0;i3=40+props
  he=lQ+32;fT=24;eQ=m*wlit
  if kd=="uncompressed":
   choice="uncompressed"
  elif kd=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if i3+he<=fT+
    eQ else"uncompressed")
  if cN or ci==0:
   reset="dict+state+props"
  elif cr:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   iU=i3;hr=he
  else:
   iU=fT;hr=eQ;reset="uncompressed"
  chunk_headers+=iU;chunk_payloads+=hr
  sm=(fT+eQ-iU-hr)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iU,hr,sm))
  counts[choice+"_chunk"]+=1;spread=iU/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kt=32/m
   for t in range(m):
    allocated[base+t]+=kt
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;kn+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kn))
    element_bases.append(charge);gR=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(gR):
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
   kn+=hr
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hr,kn))
   element_bases.append(hr)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kb=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kb)//8
  )
 varints=(dt(1),dt(unpadded),dt(n)
  )
 m9=8+sum(varints);kX=m9+(-m9)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kb,"index":kX,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kf),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dU=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
c4=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
cZ=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cu=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cB(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(dU)-1):
  if dU[idx]<=ml<dU[idx+1]:
   return(257+idx,dU[idx],c4[idx])
 return 285,258,0
def bY(of):
 of=min(max(of,1),32768)
 for idx in range(len(cZ)-1):
  if cZ[idx]<=of<cZ[idx+1]:
   return(idx,cZ[idx],cu[idx])
 return(29,cZ[29],cu[29])
def l9(lengths):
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
def m0(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ju=False,j6="dynamic",container_mode="primary",
 i5=None,ck=0):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 wlit=max(1,mq(v))if v else 0
 if i5:
  chunks=[seq[i:i+i5]for i in range(0,n,i5)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kn=0;decoded=[];ok=True;pr=tuple(0 for _ in range(286))
 kI=tuple(0 for _ in range(30));pq=tuple(0 for _ in range(19))
 mV=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*i5 if i5 else 0);m=len(chunk)
  ew=gi(set(chunk))
  sym_of={x:i for i,x in enumerate(ew)};raw=[]
  if j6=="stored":
   raw=[]
  elif j6=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jU(chunk,i,window,max_len,overlap,ju);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pm,_dn=jU(chunk,i+1,window,max_len,overlap,ju
      )
     if pm>=ell+1:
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
    ll_freq[cB(ell)[0]]+=1;dist_freq[bY(arg)[0]]+=1
  if j6!="stored":
   ll_freq[256]+=1
  if j6 in("dynamic","static"):
   hc=bv(ll_freq,list(range(286)),15)
   ey=bv(dist_freq,list(range(30)),15)
  elif j6=="fixed":
   hc={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ey={x:5 for x in range(30)}
  else:
   hc={x:0 for x in range(286)};ey={x:0 for x in range(30)}
  rJ=[hc[x]for x in range(286)]
  mG=[ey[x]for x in range(30)]
  if j6 in("dynamic","static"):
   rle=l9(rJ+mG);rb=Counter(sym for sym,_t,_e in rle)
   gL=bv(rb,list(range(19)),7)
   table=sum(gL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif j6=="fixed":
   rle=[];gL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pr=tuple(rJ);kI=tuple(mG)
   pq=tuple(gL[x]for x in range(19));mV=list(rle)
  lQ=0;lu=0;hg=0
  if j6=="stored":
   lQ=m*wlit;kn+=lQ
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lQ,
    kn))
   element_bases.append(lQ)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hc[sym_of[arg]];lu+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cB(ell);dsym,_db,dextra=bY(arg)
     charge=(hc[lsym]+lextra+ey[dsym]+dextra);hg+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gR=chunk[start:start+ell]
     for x in set(gR):
      covering_counts[x]+=1
     for x in gR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lQ+=charge;kn+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kn))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  po=(0 if j6=="stored"else hc[256])
  if j6!="stored":
   kn+=po
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,po,
    kn))
   element_bases.append(po);counts["eob"]+=1
  if j6=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lQ+po))%8
  gzip_header=80+ck;trailer=64;fP=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fP=0
  hh=(gzip_header+block_header+fP+lQ+
   po+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=fP;split["tokens"]+=lQ;split["eob"]+=po
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lu+hg,lu,hg
   ,gzip_header,block_header,fP,lQ,po,padding,
   trailer,hh))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pr
  ,"dist_lengths":kI,"cl_lengths":pq,"rle":mV,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oo(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ju=False,j6="dynamic",container_mode="primary",
 i5=None,ck=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 wlit=max(1,mq(v))if v else 0
 if i5:
  chunks=[seq[i:i+i5]for i in range(0,n,i5)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kn=0;decoded=[];ok=True;pr=tuple(0 for _ in range(286))
 kI=tuple(0 for _ in range(30));pq=tuple(0 for _ in range(19))
 mV=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*i5 if i5 else 0);m=len(chunk)
  ew=gi(set(chunk))
  sym_of={x:i for i,x in enumerate(ew)};raw=[]
  if j6=="stored":
   raw=[]
  elif j6=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jU(chunk,i,window,max_len,overlap,ju);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pm,_dn=jU(chunk,i+1,window,max_len,overlap,ju
      )
     if pm>=ell+1:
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
    ll_freq[cB(ell)[0]]+=1;dist_freq[bY(arg)[0]]+=1
  if j6!="stored":
   ll_freq[256]+=1
  if j6 in("dynamic","static"):
   hc=bv(ll_freq,list(range(286)),15)
   ey=bv(dist_freq,list(range(30)),15)
  elif j6=="fixed":
   hc={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ey={x:5 for x in range(30)}
  else:
   hc={x:0 for x in range(286)};ey={x:0 for x in range(30)}
  rJ=[hc[x]for x in range(286)]
  mG=[ey[x]for x in range(30)]
  if j6 in("dynamic","static"):
   rle=l9(rJ+mG);rb=Counter(sym for sym,_t,_e in rle)
   gL=bv(rb,list(range(19)),7)
   table=sum(gL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif j6=="fixed":
   rle=[];gL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pr=tuple(rJ);kI=tuple(mG)
   pq=tuple(gL[x]for x in range(19));mV=list(rle)
  lQ=0;lu=0;hg=0
  if j6=="stored":
   lQ=m*wlit;kn+=lQ
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lQ,
    kn))
   element_bases.append(lQ)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hc[sym_of[arg]];lu+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cB(ell);dsym,_db,dextra=bY(arg)
     charge=(hc[lsym]+lextra+ey[dsym]+dextra);hg+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gR=chunk[start:start+ell]
     for x in set(gR):
      covering_counts[x]+=1
     for x in gR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lQ+=charge;kn+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kn))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  po=(0 if j6=="stored"else hc[256])
  if j6!="stored":
   kn+=po
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,po,
    kn))
   element_bases.append(po);counts["eob"]+=1
  if j6=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lQ+po))%8
  zlib_header=16+ck;trailer=32;fP=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fP=0
  hh=(zlib_header+block_header+fP+lQ+
   po+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=fP;split["tokens"]+=lQ;split["eob"]+=po
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lu+hg,lu,hg
   ,zlib_header,block_header,fP,lQ,po,padding,
   trailer,hh))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pr
  ,"dist_lengths":kI,"cl_lengths":pq,"rle":mV,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def qW(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ju=False,j6="dynamic",container_mode="primary",
 i5=None,ck=0):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 wlit=max(1,mq(v))if v else 0
 if i5:
  chunks=[seq[i:i+i5]for i in range(0,n,i5)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 kn=0;decoded=[];ok=True;pr=tuple(0 for _ in range(286))
 kI=tuple(0 for _ in range(30));pq=tuple(0 for _ in range(19))
 mV=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*i5 if i5 else 0);m=len(chunk)
  ew=gi(set(chunk))
  sym_of={x:i for i,x in enumerate(ew)};raw=[]
  if j6=="stored":
   raw=[]
  elif j6=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jU(chunk,i,window,max_len,overlap,ju);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pm,_dn=jU(chunk,i+1,window,max_len,overlap,ju
      )
     if pm>=ell+1:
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
    ll_freq[cB(ell)[0]]+=1;dist_freq[bY(arg)[0]]+=1
  if j6!="stored":
   ll_freq[256]+=1
  if j6 in("dynamic","static"):
   hc=bv(ll_freq,list(range(286)),15)
   ey=bv(dist_freq,list(range(30)),15)
  elif j6=="fixed":
   hc={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ey={x:5 for x in range(30)}
  else:
   hc={x:0 for x in range(286)};ey={x:0 for x in range(30)}
  rJ=[hc[x]for x in range(286)]
  mG=[ey[x]for x in range(30)]
  if j6 in("dynamic","static"):
   rle=l9(rJ+mG);rb=Counter(sym for sym,_t,_e in rle)
   gL=bv(rb,list(range(19)),7)
   table=sum(gL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif j6=="fixed":
   rle=[];gL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pr=tuple(rJ);kI=tuple(mG)
   pq=tuple(gL[x]for x in range(19));mV=list(rle)
  lQ=0;lu=0;hg=0
  if j6=="stored":
   lQ=m*wlit;kn+=lQ
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lQ,
    kn))
   element_bases.append(lQ)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hc[sym_of[arg]];lu+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cB(ell);dsym,_db,dextra=bY(arg)
     charge=(hc[lsym]+lextra+ey[dsym]+dextra);hg+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gR=chunk[start:start+ell]
     for x in set(gR):
      covering_counts[x]+=1
     for x in gR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lQ+=charge;kn+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kn))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  po=(0 if j6=="stored"else hc[256])
  if j6!="stored":
   kn+=po
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,po,
    kn))
   element_bases.append(po);counts["eob"]+=1
  if j6=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lQ+po))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=ck if mi==0 else 0;fP=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   fP=0
  hh=(local_header+central_directory+eocd+extra+block_header+
   fP+lQ+po+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=fP;split["tokens"]+=lQ;split["eob"]+=po
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lu+hg,lu,hg
   ,local_header,block_header,fP,lQ,po,padding,
   central_directory,eocd,extra,hh))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pr
  ,"dist_lengths":kI,"cl_lengths":pq,"rle":mV,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if j6=="stored"else 8)}
hP=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def h3(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(hP,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fb(header):
 return sum(header)
def qK(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kz=None):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if kz:
  chunks=[seq[i:i+kz]for i in range(0,n,kz)]or[[]]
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
 fo=0;iG=0
 if fmt in("pax","longname"):
  fo=1;iG=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 dy=0;fg=0;ev=0;iU=0;dz=0
 kn=0;decoded=[];ok=True;g0=None;kJ=0;qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   qH=m*wlit;data_bytes=dict_bytes+(qH+7)//8;data_bits=qH
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  gI=((data_bytes+511)//512)*512 if data_bytes else 0
  mo=gI-data_bytes
  hdr=h3(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   g0=hdr;kJ=data_bytes
  iU+=4096;dz+=8*gI;dy+=data_bits
  fg+=byte_pad;ev+=mo;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=gI//512
  nI.append((ei,m,fmt,data_mode,m,4096,8*gI,8*mo+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   kn+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 pn=8*512*end_blocks
 subtotal_bytes=512*fo+(512 if fo else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in nI)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jb=8*record_bytes;kC=8*iG;mR=len(chunks)
 split={"header_name":800*mR,"header_rest":3296*mR,
  "extra_entry":kC,"data_bits":dy,"dictionary":8*
  dict_bytes*mR if data_mode=="dictionary"else 0,"byte_padding":
  fg,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in nI)),"end_blocks":pn,"record_padding":
  jb}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dy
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
 checksum=fb(g0)if g0 else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":mR,
  "chunk_size":kz or 0,"window":blocking,"per_chunk":tuple(
  nI),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dz,"packed_bytes":
  dz//8,"metadata":{"bytes":total_bytes,"pack":mR,
  "unpack":end_blocks,"files":mR+fo,"name_bytes":len(
  name)},"lit_bits":dy,"rep_bits":fg,"exp_bits":
  split["block_padding"],"uncomp_bits":jb,"files":mR+
  fo,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":kJ,
  "data_blocks_bytes":((kJ+511)//512)*512 if kJ else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
f0=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def f4(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def l7(fmt,kT,p3):
 total=kT+p3+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def ef(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def mC(seq,fmt="newc",trailer=True,archive_block=512,nB=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kz=None):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if kz:
  chunks=[seq[i:i+kz]for i in range(0,n,kz)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  name=b"x"
 elif nB=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 dy=0;fg=0;kn=0;decoded=[];ok=True;qh=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 kK=();kJ=0;iK=0;eA=0;subtotal_bytes=0
 def iG(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def me(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=iG(kind)
  hdr,_vals=f4(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=l7(fmt,len(hdr),len(ename));dpad=ef(fmt,len(edata))
  sv=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sv
  subtotal_bytes+=sv;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  me(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  hdr,vals=f4(name,data_bytes,fmt=fmt,check=check)
  npad=l7(fmt,len(hdr),len(name));dpad=ef(fmt,data_bytes)
  if ei==0:
   kK=vals;kJ=data_bytes;iK=check;eA=dpad
  rN=6 if fmt!="binary"else 2;split["header_magic"]+=8*rN
  split["header_fields"]+=8*(len(hdr)-rN);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  iC=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=iC
  dy+=data_bits;fg+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nI.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 if extra_entry=="hardlink":
  me("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=f4(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=l7(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  h6=(-subtotal_bytes)%archive_block
 else:
  h6=0
 split["archive_padding"]=8*h6;total=sum(split.values())
 hr=dy
 if container_mode=="data_only":
  total=hr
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
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mR=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mR,"chunk_size":kz or 0,"window":archive_block,
  "per_chunk":tuple(nI),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(kJ+eA),
  "packed_bytes":kJ+eA,"metadata":{"bytes":
  total_bytes,"pack":mR,"unpack":1 if trailer else 0,"files":
  mR+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dy,"rep_bits":fg,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  mR+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":iK,"check_hex":"%08x"%iK,
  "data_bytes":kJ,"data_padded_bytes":kJ+eA,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":h6,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":kK,
  "header_hex":tuple("%08x"%x for x in kK),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":nI[0][5]//8 if nI else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jz=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
l5=b"!<arch>\n";dQ=b"!<thin>\n"
def jJ(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def f2(data_bytes):
 return data_bytes%2
def q5(seq,fmt="primary",nB="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kz=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if kz:
  chunks=[seq[i:i+kz]for i in range(0,n,kz)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="x/"
 elif nB=="no_slash":
  member_name="identifiers"
 elif nB=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 dy=0;fg=0;kn=0;decoded=[];ok=True;qh=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 kK=();ft=();kJ=0;eA=0;kE=()
 fp=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mf(jt):
  nonlocal kE,fp
  hdr,vals,renders=jJ("//",len(jt),mtime=mtime,uid=uid,
   gid=gid)
  dpad=f2(len(jt));sv=60+len(jt)+dpad
  split["extra_member"]+=8*sv;counts["extra_member"]+=1;kE=vals
  fp=renders
 if fmt=="gnu"or nB=="long":
  mf((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=jJ("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;kE=vals
  fp=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
   name_field="#1/11";lL=data_bytes+11;split["extra_member"]+=88
   dpad=f2(lL)
  elif fmt=="gnu"or nB=="long":
   name_field="/0";lL=data_bytes;dpad=f2(data_bytes)
  else:
   name_field=member_name;lL=data_bytes;dpad=f2(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=jJ(name_field,lL,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   kK=vals;ft=renders;kJ=data_bytes;eA=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dy+=data_bits
  fg+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  nI.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 total=sum(split.values());hr=0 if fmt=="thin"else dy
 if container_mode=="data_only":
  total=hr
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
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mR=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mR,"chunk_size":kz or 0,"window":68,"per_chunk":tuple(
  nI),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else kJ)+
  eA),"packed_bytes":(0 if fmt=="thin"else kJ)+
  eA,"metadata":{"bytes":total_bytes,"pack":mR,
  "unpack":extra_n,"files":mR+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dy,"rep_bits":fg,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":mR+
  extra_n,"extra_n":extra_n,"archive_blocks":mR+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":kJ,"check_hex":str(
  kJ).ljust(10),"data_bytes":kJ,"data_padded_bytes":
  kJ+eA,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":eA,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":kK,
  "header_hex":ft,"trailer_vals":kE,"trailer_hex":
  fp,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dY=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
c5=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def md(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gh(value):
 return len(md(value))
def jY(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def jX(fields):
 size=len(fields);body=md(size)+fields;crc=jY(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dm(solid=False):
 fields=(md(1)+md(0)+md(1 if solid else 0))
 return jX(fields)
def em():
 fields=(md(5)+md(0)+md(0))
 return jX(fields)
def dl(name,data_bytes,qP=None):
 if qP is None:
  qP=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,qP,32,0,2,len(name_b))
 fields=b"".join(md(x)for x in vals)+name_b;block,crc,size=jX(fields)
 renders=tuple(tuple(md(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gh(size)),("type",1),(
  "header_flags",1),("data_size",gh(data_bytes)),("file_flags",
  1),("unpacked_size",gh(qP)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gh(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def ql(seq,rar4=False,solid=False,extra_block=None,nB=
 "primary",container_mode="primary",data_mode="wlit",kz=None,
 fO=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if kz or fO:
  size=kz or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="x"
 elif nB=="long":
  member_name="a"*101
 elif nB=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 dy=0;fg=0;kn=0;decoded=[];ok=True;qh=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 iI={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*iI[extra_block];counts["extra_member"]+=1
 first={};sF=len(chunks)if fO else 1;nY=7 if rar4 else 8
 lj=13 if rar4 else 8;split["signature"]+=8*nY*sF
 split["main_header"]+=8*lj*sF;split["end_header"]+=64*sF
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  directory=nB=="directory";stored=0 if directory else data_bytes
  qP=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dl(member_name,stored,
   qP)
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
  dy+=data_bits;fg+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nI.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 total=sum(split.values())
 hr=0 if nB=="directory"else dy
 if container_mode=="data_only":
  total=hr
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  mJ=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in mJ)
  for k in mJ:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mR=len(chunks);total_bytes=total//8
 main_block,main_crc,lm=dm(solid)
 mP,rr,mQ=em()
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mR,"chunk_size":(kz or 4096)if(kz or
  fO)else 0,"window":51,"per_chunk":tuple(nI),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":mR,"unpack":extra_n,
  "files":mR+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dy,"rep_bits":fg,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":mR+extra_n,"extra_n"
  :extra_n,"archive_blocks":mR+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  md(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+mR+extra_n+(2*(sF-1)if fO else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,lm,rr,mQ),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,mQ,rr),
  "trailer_hex":tuple(tuple(md(x))for x in(5,0,0)),"magic":
  c5 if rar4 else dY,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dR=tuple(b"MSCF")
def oI(value):
 return int(value).to_bytes(2,"little")
def oJ(value):
 return int(value).to_bytes(4,"little")
def o1(seq,fS=0,reserved_area=False,nK=False,
 set_id=0,m8=0,nB="primary",container_mode="primary",
 data_mode="wlit",kz=None,iN=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz or iN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="x"
 elif nB=="long":
  member_name="a"*101
 elif nB=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=nB=="directory";files=len(chunks)
 folders=files if iN else 1
 iG=12 if reserved_area else 24 if nK else 0
 extra_n=1 if reserved_area else 2 if nK else 0
 flags=0x0004 if reserved_area else 0x0003 if nK else 0
 coff_files=36+iG+8*folders;gK=16+len(member_name)+1
 data_start=coff_files+gK*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nI=[];ke=[];dy=0
 fg=0;kn=0;decoded=[];ok=True;qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dy+=data_bits;fg+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nI.append((ei,m,"cab",data_mode,m,8*gK,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 total_blocks=sum(r["blocks"]for r in ke)
 hC=sum(r["stored"]for r in ke)
 total_bytes=data_start+hC+8*total_blocks;folder_starts=[]
 cursor=data_start
 if iN:
  for row in ke:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bE=[r["blocks"]for r in ke]if iN else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if nK else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dy,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fg}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hr=0 if directory else dy
 if container_mode=="data_only":
  total=hr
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
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0]
 iL=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,m8,folder_starts[0],total_blocks,fS,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(oJ(total_bytes)),tuple(oJ(
  coff_files)),tuple(oJ(folder_starts[0])),tuple(oI(
  total_blocks)),tuple(oI(fS)),tuple(oJ(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(nI)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oJ(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hC,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,iL,iL,first["blocks"]),
  "trailer_hex":(tuple(oJ(0)),tuple(oI(iL)),tuple(
  oI(iL))),"magic":dR,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":gK,
  "trailer_padded":8,"member_name":member_name,"end_magic":(fS
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bE),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
qZ=(0x60,0xEA)
def oG(value):
 return int(value).to_bytes(2,"little")
def oH(value):
 return int(value).to_bytes(4,"little")
def oF(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def oV(seq,method=0,mW=None,extended=False,du=0
 ,file_comment=0,nB="primary",container_mode="primary",data_mode=
 "wlit",kz=None):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="x"
 elif nB=="long":
  member_name="a"*101
 elif nB=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gv="identifiers.arj";directory=nB=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lk={"volume":0x04,"chapter":0x08}.get(mW,0)
 file_flags=0x01 if mW=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if du else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gv)+1+du+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nI=[];ke=[];dy=0
 fg=0;kn=0;decoded=[];ok=True;qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dy+=data_bits;fg+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nI.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 hC=sum(r["stored"]for r in ke)
 total_bytes=main_block+files*file_block+hC+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gv),"main_name_nul":8
  ,"main_comment":8*du,"main_comment_nul":8,"main_crc":32,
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
  directory else dy,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fg,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hr=0 if directory else dy
 if container_mode=="data_only":
  total=hr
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
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0];archive_blocks=files+2
 li=(oG(0xEA60)+oG(30)+bytes([30,11,1,2,lk,0,
  2,0])+oH(0)+oH(0)+oH(total_bytes)+oH(0)+
  oG(0)+oG(0)+bytes([0,0]))
 assert len(li)==34
 main_crc=oF(li+gv.encode()+b"\x00"+b"c"*
  du+b"\x00")
 kG=(oG(0xEA60)+oG(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+oH(0)+oH(first["stored"])+
  oH(first["stored"])+oH(oF(first["payload"]))+oG
  (0)+oG(0x20)+oG(0))
 assert len(kG)==34
 file_crc=oF(kG+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lk,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  oF(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(li),tuple(gv.encode()),(0,),tuple(
  oH(main_crc)),tuple(kG),tuple(member_name.encode()),(0,),
  tuple(oH(file_crc)),tuple(oG(0xEA60)+oG(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(nI),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oH(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hC,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lk,file_flags),"trailer_hex":(
  tuple(oG(0xEA60)),tuple(oG(0)),tuple(oH(main_crc))),
  "magic":qZ,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lk,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
hO="-lh0-"
def oN(value):
 return int(value).to_bytes(2,"little")
def oO(value):
 return int(value).to_bytes(4,"little")
def jT(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def e3(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def pJ(seq,method="-lh0-",level=1,fn=None,nB=
 "primary",container_mode="primary",data_mode="wlit",kz=None):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="x"
 elif nB=="long":
  member_name="a"*101
 elif nB=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=nB=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=e3(fn)
 extra_n=1 if fn else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cm=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 ke=[];dy=0;fg=0;kn=0;decoded=[];ok=True
 qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dy+=data_bits;fg+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nI.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 hC=sum(r["stored"]for r in ke)
 total_bytes=files*header_block+hC+1;rA=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rA*files,"os_id":8*rA*files,"extended_size":16*rA*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dy,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fg,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hr=0 if directory else dy
 if container_mode=="data_only":
  total=hr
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
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0];archive_blocks=files+1
 crc16=jT(first["payload"])
 body=(method.encode()+oO(first["stored"])+oO(first["stored"]
  )+oO(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(oN(crc16)+b"U"+oN(len(extended_data)))
 assert len(body)==cm;checksum=sum(body)%256
 lL=(oN(cm)if level==2 else bytes([
  cm]))
 header_bytes=(lL+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cm,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(lL),(checksum,),tuple(method.encode()),tuple(
  oO(first["stored"])),tuple(member_name.encode()),tuple(oN(
  crc16)),(0x55,)if level else(),tuple(oN(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(nI),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hC,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  oN(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
hK=2;hJ=0x1A
def oD(value):
 return int(value).to_bytes(2,"little")
def oE(value):
 return int(value).to_bytes(4,"little")
def jK(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def oU(seq,method=2,nB="primary",container_mode="primary",
 data_mode="wlit",kz=None):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="x"
 elif nB=="long13":
  member_name="a"*13
 elif nB=="truncated":
  member_name=("a"*101)[:13]
 elif nB=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kF=member_name[:13];rY=13-len(kF)
 directory=nB=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nI=[];ke=[];dy=0
 fg=0;kn=0;decoded=[];ok=True;qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dy+=data_bits;fg+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nI.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 hC=sum(r["stored"]for r in ke)
 total_bytes=files*header_block+hC+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kF)*
  files,"nul_padding":8*rY*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dy,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fg,
  "end_marker":16}
 total=sum(split.values());hr=0 if directory else dy
 if container_mode=="data_only":
  total=hr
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
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0];archive_blocks=files+1
 crc16=jK(first["payload"]);field=kF.encode()+bytes(rY)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+oE(first["stored"])+
  oD(0x0021)+oD(0)+oD(crc16)+oE(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kF,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kF),rY,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(oE(first["stored"
  ])),tuple(oD(0x0021)),tuple(oD(crc16)),tuple(oE(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(nI),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hC,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,rY,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(oD(crc16))),"magic":(
  0x1A,method),"namesize":len(kF),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kF),rY),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
hQ=0;oA=0xFDC4A7DC
def oR(value):
 return int(value).to_bytes(2,"little")
def oS(value):
 return int(value).to_bytes(4,"little")
def j1(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def j2(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qX(seq,method=0,nB="primary",container_mode="primary",
 data_mode="wlit",kz=None,du=0,fk=0,
 sE=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="x"
 elif nB=="long13":
  member_name="a"*13
 elif nB=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kF=member_name[:13];rY=13-len(kF);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if du else 0)+(1 if fk else 0)+(1 if
  sE else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nI=[];ke=[];dy=0
 fg=0;kn=0;decoded=[];ok=True;qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dy+=data_bits;fg+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nI.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 hC=sum(r["stored"]for r in ke)
 iG=du+files*(fk+sE)
 total_bytes=archive_block_bytes+du+files*header_block+iG\
  -du+hC
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kF)*files,
  "nul_padding":8*rY*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  iG,"data_bits":0 if directory else dy,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fg}
 total=sum(split.values());hr=0 if directory else dy
 gu=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 ky=tuple(k for k in split if k not in gu and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hr
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gu)
  for k in gu:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in ky)
  for k in ky:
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
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0];archive_blocks=files+1
 crc16=j1(first["payload"]);field=kF.encode()+bytes(rY)
 assert len(field)==13;first_offset=archive_block_bytes+du;offsets=[]
 pos=first_offset
 for r in ke:
  offsets.append(pos);pos+=header_block+sE+fk+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=j1(first["payload"])
 crc32=j2(first["payload"])
 bB=archive_block_bytes if du else 0
 cf=(offsets[0]+header_block+sE if fk else
  0)
 next_offset=offsets[1]if files>1 else 0
 ff=(oS(oA)+oS(first_offset)+oS(0)+
  bytes([2,10])+oS(bB)+oR(du)+
  bytes(12)+bytes(2))
 assert len(ff)==34
 iC=(oS(oA)+oS(next_offset)+oS(offsets[0
  ])+oR(0x0021)+oR(0)+oR(crc16)+oS(first["stored"
  ])+oS(first["stored"])+bytes([2,10,deleted,0])+oS(
  cf)+oR(fk)+field+bytes([sE,0])+
  oS(crc32)+bytes(1))
 assert len(iC)==header_block;header_bytes=ff+iC
 checksum=crc16
 header_vals=(oA,first_offset,0,2,10,bB,
  du,12,oA,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cf,
  fk,kF,sE,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kF),rY,13,method)
 header_hex=(tuple(oS(oA)),tuple(oS(first_offset)),
  tuple(oS(0)),(2,),(10,),tuple(oS(bB)),
  tuple(oR(du)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (oS(oA)),tuple(oS(next_offset)),tuple(oS(
  offsets[0])),tuple(oR(0x0021)),tuple(oR(0)),tuple(oR(
  crc16)),tuple(oS(first["stored"])),tuple(oS(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(oS(cf)),tuple(
  oR(fk)),tuple(field),(sE,),(0,),tuple(oS(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(nI),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,rY,files)
  ,"trailer_hex":((0,),tuple(field),tuple(oR(crc16))),"magic":(
  oA,),"namesize":len(kF),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kF),rY),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jE=b"PACK"
def oP(value):
 return int(value).to_bytes(4,"little")
def qf(seq,nB="primary",container_mode="primary",data_mode=
 "wlit",kz=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="x"
 elif nB=="long56":
  member_name="a"*56
 elif nB=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kF=member_name[:56];rY=56-len(kF);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 ke=[];dy=0;fg=0;kn=0;decoded=[];ok=True
 qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dy+=data_bits;fg+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nI.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 hC=sum(r["stored"]for r in ke);iG=0
 total_bytes=archive_block_bytes+hC+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kF)*files,"nul_padding":8*rY*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dy,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fg}
 total=sum(split.values());hr=dy
 gu=("magic","directory_offset","directory_length")
 ky=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hr
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gu)
  for k in gu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ky)
  for k in ky:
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
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0];archive_blocks=files+1
 field=kF.encode()+bytes(rY);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in ke:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in ke:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 ff=(jE+oP(dir_offset)+oP(dir_length))
 assert len(ff)==12
 iC=(field+oP(offsets[0])+oP(first["stored"]))
 assert len(iC)==header_block;header_bytes=ff+iC
 header_vals=("PACK",dir_offset,dir_length,kF,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kF),rY,56,0,layout,data_mode)
 header_hex=(tuple(jE),tuple(oP(dir_offset)),tuple(oP
  (dir_length)),tuple(field),tuple(oP(offsets[0])),tuple(oP(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(nI),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rY,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kF),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kF),rY),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
jG=b"PWAD"
def oQ(value):
 return int(value).to_bytes(4,"little")
def qR(seq,nB="primary",lg="primary",container_mode=
 "primary",data_mode="wlit",kz=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="X"
 elif nB=="lower":
  member_name="identifi"
 elif nB=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kF=member_name[:8];rY=8-len(kF)
 magic=b"IWAD"if lg=="iwad"else jG;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 ke=[];dy=0;fg=0;kn=0;decoded=[];ok=True
 qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dy+=data_bits;fg+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nI.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 hC=sum(r["stored"]for r in ke);iG=0
 total_bytes=archive_block_bytes+hC+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kF)*files,"nul_padding":8*
  rY*files,"extra_entry":0,"data_bits":dy,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fg}
 total=sum(split.values());hr=dy
 gu=("magic","numlumps","infotableofs")
 ky=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hr
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gu)
  for k in gu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ky)
  for k in ky:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0];archive_blocks=files+1
 field=kF.encode()+bytes(rY);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in ke:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in ke:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 ff=(magic+oQ(files)+oQ(dir_offset))
 assert len(ff)==12
 iC=(oQ(offsets[0])+oQ(first["stored"])+field)
 assert len(iC)==header_block;header_bytes=ff+iC
 header_vals=(magic.decode(),files,dir_offset,kF,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kF),rY,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(oQ(files)),tuple(oQ(
  dir_offset)),tuple(oQ(offsets[0])),tuple(oQ(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(nI),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rY,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kF),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kF),rY),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dT=b"KenSilverman"
def oK(value):
 return int(value).to_bytes(4,"little")
def pw(seq,nB="primary",qE="primary",container_mode=
 "primary",data_mode="wlit",kz=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="X.DAT"
 elif nB=="lower":
  member_name="identifi.dat"
 elif nB=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kF=member_name[:12];rY=12-len(kF)
 signature=b"kensilverman"if qE=="lower_sig"else dT;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 ke=[];dy=0;fg=0;kn=0;decoded=[];ok=True
 qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dy+=data_bits;fg+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nI.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 hC=sum(r["stored"]for r in ke);iG=0
 total_bytes=archive_block_bytes+hC+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kF)*files
  ,"nul_padding":8*rY*files,"size":32*files,"extra_entry":0,
  "data_bits":dy,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fg}
 total=sum(split.values());hr=dy
 gu=("signature","numfiles");ky=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hr
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gu)
  for k in gu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ky)
  for k in ky:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0];archive_blocks=files+1
 field=kF.encode()+bytes(rY);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in ke:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in ke:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 ff=(signature+oK(files));assert len(ff)==16
 iC=(field+oK(first["stored"]));assert len(iC)==header_block
 header_bytes=ff+iC
 header_vals=(signature.decode(),files,dir_offset,kF,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kF),rY,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oK(files)),tuple(oK(
  dir_offset)),tuple(field),tuple(oK(first["stored"])),tuple(
  oK(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(nI),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rY,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kF),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kF),rY),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dV=b"DHF"
def oL(value):
 return int(value).to_bytes(4,"little")
def pz(seq,nB="primary",qE="primary",container_mode=
 "primary",data_mode="wlit",kz=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 size=kz
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nB=="short":
  member_name="X.DAT"
 elif nB=="lower":
  member_name="identifiers.d"
 elif nB=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kF=member_name[:13];rY=13-len(kF)
 signature=b"dhf"if qE=="lower_sig"else dV;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nI=[]
 ke=[];dy=0;fg=0;kn=0;decoded=[];ok=True
 qh=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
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
  ke.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dy+=data_bits;fg+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nI.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
   elements.append((len(elements)+1,ei,"literal",qh+t+1,1,(x,index[
    x]),charge,kn))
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
  qh+=m
 hC=sum(r["stored"]for r in ke);iG=0
 total_bytes=archive_block_bytes+hC+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kF)*files
  ,"nul_padding":8*rY*files,"size":32*files,"extra_entry":0,
  "data_bits":dy,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fg}
 total=sum(split.values());hr=dy
 gu=("signature","numfiles");ky=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hr
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gu)
  for k in gu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ky)
  for k in ky:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hr
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ke[0];archive_blocks=files+1
 field=kF.encode()+bytes(rY);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in ke:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in ke:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 ff=(signature+oL(files));assert len(ff)==7
 iC=(field+oL(first["stored"]));assert len(iC)==header_block
 header_bytes=ff+iC
 header_vals=(signature.decode(),files,dir_offset,kF,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kF),rY,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oL(files)),tuple(oL(
  dir_offset)),tuple(field),tuple(oL(first["stored"])),tuple(
  oL(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hr,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(nI),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hC,"packed_bytes":hC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dy,"rep_bits":
  fg,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rY,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kF),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kF),rY),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
hN=b"(This file must be converted with BinHex 4.0)"
eU=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(eU)==64;assert len(hN)==45
def jP(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dd(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def f9(data):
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
def jQ(data,qz):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qz and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pA(seq,h8="primary",line_mode="lf",wrap=64,nB=
 "primary",n9="primary",fK="empty",qy="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if nB=="short":
  member_name="X.DAT"
 elif nB=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 n8="BINA"if n9=="bina_muse"else"TEXT"
 rh="MUSE"if n9=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qr=payload if fK=="copy"else b"";name_bytes=member_name.encode()
 kU=(bytes([len(name_bytes)])+name_bytes+bytes([0])+n8.
  encode()+rh.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qr).to_bytes(4,"big"))
 kQ=jP(kU);pd=jP(payload)
 hv=jP(qr);header=kU+kQ.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pd.to_bytes(2,"big")+qr+hv.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=kU+payload+qr
 else:
  binary=(header+payload+pd.to_bytes(2,"big")+qr+hv
   .to_bytes(2,"big"))
 gF=len(binary)
 if qy=="run":
  rle,escaped=f9(binary)
 else:
  rle,escaped=dd(binary)
 nT=len(rle);encoded_chars=(8*nT+5)//6
 qe=encoded_chars*6-8*nT
 acc=int.from_bytes(rle,"big")<<qe if nT else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(eU[(acc>>shift)&63])
 rq="".join(chars).encode();assert len(rq)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rq[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 k2=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=hN
 if h8 in("no_banner","banner_excluded"):
  h9=b"";h7=0;et=0
 elif h8=="banner_no_lf":
  h9=banner;h7=8*len(banner);et=0
 else:
  h9=banner+eol;h7=8*len(banner);et=8*len(eol)
 if h8=="colons_lfs_excluded":
  text=banner+rq
  split={"banner":h7,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(h9+b":"+body+b":"+eol)
  split={"banner":h7,"banner_lf":et,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*k2,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if h8 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if h8=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif h8=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if h8!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rq:
   ok=False
  rev={c:i for i,c in enumerate(eU)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qe and value&((1<<qe)-1):
   ok=False
  qx=(value>>qe).to_bytes(nT,"big")if nT else b""
  if qx!=rle:
   ok=False
  il=jQ(qx,qy=="run")
  if il!=binary:
   ok=False
  if container_mode=="no_header":
   fork=il[:data_bytes]if il else b""
   rest=il[data_bytes:]if il else b""
   if len(rest)!=4+len(qr):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pd:
    ok=False
   elif rest[2:2+len(qr)]!=qr:
    ok=False
   elif int.from_bytes(rest[2+len(qr):],"big")!=hv:
    ok=False
  elif container_mode=="no_crcs":
   fork=il[len(kU):len(kU)+data_bytes]if il else b""
   if il[:len(kU)]!=kU:
    ok=False
  else:
   if il[:len(header)]!=header:
    ok=False
   fork=il[len(header):len(header)+data_bytes]if il else b""
   tail=il[len(header)+data_bytes:]if il else b""
   if len(tail)!=4+len(qr):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pd:
    ok=False
   elif tail[2:2+len(qr)]!=qr:
    ok=False
   elif int.from_bytes(tail[2+len(qr):],"big")!=hv:
    ok=False
   if jP(kU)!=kQ:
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
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(hN.decode(),member_name,0,n8,rh,0,
  data_bytes,len(qr),kQ,pd,hv,gF,
  nT,escaped,encoded_chars,k2,qe,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(n8.encode()),tuple(rh.
  encode()),tuple(kQ.to_bytes(2,"big")),tuple(pd.to_bytes(2
  ,"big")),tuple(hv.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qr)),("encoded_chars",encoded_chars),("lines"
  ,k2))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":nI,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*nT,"packed_bytes":nT,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":iU,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gF,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gF,"archive_pad_bytes":qe,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(kQ,pd,
  hv,escaped),"trailer_hex":(tuple(kQ.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(hN.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  k2,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rq}
def ca(data,om):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if om=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def b9(chars,om):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if om=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qQ(seq,nJ="644",nB="primary",line_mode="lf",
 om="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if nB=="short":
  member_name="X.DAT"
 elif nB=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nJ;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iW=f"begin {perm} {member_name}";iV=iW.encode()+eol
 ol=b"`"if om=="backtick"else b" ";zero_line=ol+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lw=len(chunks);fj=[];mY=0;space_count=0;kp=[]
 for chunk in chunks:
  enc,pad,spaces=ca(chunk,om);mY+=pad
  space_count+=spaces;fj.append(enc)
  if container_mode=="length_excluded":
   kp.append(enc)
  else:
   kp.append(bytes([32+len(chunk)])+enc)
 rq=b"".join(fj);encoded_chars=len(rq)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 p4=container_mode in("no_header_end","header_end_excluded")
 kM=b""if p4 else iV;kN=b""if p4 else end_line
 body=b"".join(line+eol for line in kp)
 text=kM+body+zero_line+kN
 split={"header":0 if p4 else 8*len(iW),"header_lf":0 if
  p4 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lw,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lw,"zero_line":8*len(zero_line),
  "end_line":0 if p4 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hp=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=ol:
    length=raw[0]-32;rp=4*((length+2)//3)
    kc=b9(raw[1:1+rp],om)
    if kc is None or length<1:
     ok=False
     break
    parts.append(kc[:length]);raw=raw[1+rp:]
   if raw!=ol:
    ok=False
   hp=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=ol:
    ok=False;dx=lines
   else:
    dx=lines[:-1]
   if len(dx)!=lw:
    ok=False
   parts=[]
   for line in dx:
    if container_mode=="length_excluded":
     kc=b9(line,om)
     if kc is None:
      ok=False;kc=b""
     parts.append(kc)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kc=b9(line[1:],om)
     if kc is None:
      ok=False;kc=b""
     parts.append(kc[:length])
   hp=b"".join(parts)
   if container_mode=="length_excluded":
    hp=hp[:data_bytes]
  if hp!=payload:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"uue",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,int(perm),om,chunk_size,
  data_bytes,lw,len(iV),encoded_chars,mY,byte_pad
  ,len(text),lw,lw,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iW.encode()),tuple(ol),tuple(b"end"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("chunks",
  lw),("encoded_chars",encoded_chars),("length_chars",lw)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nI,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mY,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mY,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mY,"archive_pad_bytes":mY,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lw,encoded_chars,mY,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"crc32":0,
  "archive_block_bytes":len(iV)+len(zero_line)+len(end_line),
  "dir_offset":len(iV),"dir_length":lw,"offsets":(len(
  iV),),"header_bytes":iV,"uue_text":text,"uue_data":
  payload,"uue_encoded":rq}
fX=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cd(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jy=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jy+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(fX[group])
 return bytes(out),pad,jy
def cb(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in fX:
    group=fX.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qT(seq,nJ="644",nB="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if nB=="short":
  member_name="X.DAT"
 elif nB=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nJ;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iW=f"begin {perm} {member_name}";iV=iW.encode()+eol
 ol=b" "if alphabet_mode=="uue"else b"+";zero_line=ol+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lw=len(chunks);fj=[];mY=0;zero_count=0;kp=[]
 for chunk in chunks:
  enc,pad,zeros=cd(chunk,alphabet_mode);mY+=pad
  zero_count+=zeros;fj.append(enc)
  if container_mode=="length_excluded":
   kp.append(enc)
  else:
   if alphabet_mode=="uue":
    i0=bytes([32+len(chunk)])
   else:
    i0=fX[len(chunk):len(chunk)+1]
   kp.append(i0+enc)
 rq=b"".join(fj);encoded_chars=len(rq)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 p4=container_mode in("no_header_end","header_end_excluded")
 kM=b""if p4 else iV;kN=b""if p4 else end_line
 body=b"".join(line+eol for line in kp)
 text=kM+body+zero_line+kN
 split={"header":0 if p4 else 8*len(iW),"header_lf":0 if
  p4 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lw,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lw,"zero_line":8*len(zero_line),
  "end_line":0 if p4 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hp=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=ol:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in fX:
     length=fX.index(raw[0])
    else:
     length= -1
    rp=4*((length+2)//3)
    kc=cb(raw[1:1+rp],alphabet_mode)
    if kc is None or length<1:
     ok=False
     break
    parts.append(kc[:length]);raw=raw[1+rp:]
   if raw!=ol:
    ok=False
   hp=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=ol:
    ok=False;dx=lines
   else:
    dx=lines[:-1]
   if len(dx)!=lw:
    ok=False
   parts=[]
   for line in dx:
    if container_mode=="length_excluded":
     kc=cb(line,alphabet_mode)
     if kc is None:
      ok=False;kc=b""
     parts.append(kc)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in fX:
      length=fX.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kc=cb(line[1:],alphabet_mode)
     if kc is None:
      ok=False;kc=b""
     parts.append(kc[:length])
   hp=b"".join(parts)
   if container_mode=="length_excluded":
    hp=hp[:data_bytes]
  if hp!=payload:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"xxe",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lw,len(iV),encoded_chars,mY,byte_pad
  ,len(text),lw,lw,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iW.encode()),tuple(ol),tuple(b"end"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("chunks",
  lw),("encoded_chars",encoded_chars),("length_chars",lw)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nI,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mY,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mY,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mY,"archive_pad_bytes":mY,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lw,encoded_chars,mY,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"crc32":0,
  "archive_block_bytes":len(iV)+len(zero_line)+len(end_line),
  "dir_offset":len(iV),"dir_length":lw,"offsets":(len(
  iV),),"header_bytes":iV,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rq,"xxe_alphabet":fX}
def gs(payload,line_size,iE,container_mode):
 o8={0,10,13,61}
 if iE=="tab":
  o8=o8|{9}
 emitted=bytearray();ob=0;rv=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;oW=len(emitted)%line_size==0
  k3=(oW and c in(32,46)and iE!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);ob+=1
  elif c in o8 or k3:
   emitted.append(61);emitted.append((c+64)%256);rv+=1
   if k3 and c not in o8:
    line_start_escapes+=1
  else:
   emitted.append(c);ob+=1
 return(bytes(emitted),ob,rv,line_start_escapes)
def bo(emitted,container_mode):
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
def oi(seq,line_size=128,nB="primary",line_mode="crlf",
 iE="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gi(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mq(v))if v else 0
 if nB=="short":
  member_name="X.DAT"
 elif nB=="lower":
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
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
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
  iW=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  iW=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 iP=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  iP+=f" pcrc32={crc32:08x}"
 iV=iW.encode()+eol;iO=iP.encode()+eol
 emitted,ob,rv,line_start_escapes=gs(payload,
  line_size,iE,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"unescaped_bytes":8*ob,
  "escape_introducers":8*(rv-line_start_escapes),"escaped_bytes":8*(
  rv-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*nD,"footer":0 if p4 else 8
  *len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   if f"size={data_bytes}"not in iW:
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   if f"crc32={crc32:08x}"not in iP:
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;nQ=len(emitted)
   while nQ>0:
    take=min(line_size,nQ);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);nQ-=take
   if pos!=len(raw):
    ok=False
   gY=b"".join(parts)
  elif not eol:
   gY=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gY=b"".join(rows)
  if gY!=emitted:
   ok=False
  hp=bo(gY,container_mode)
  if hp is None:
   ok=False;hp=b""
  if hp!=payload:
   ok=False
  if binascii.crc32(hp)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"yenc",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,iE,line_size,
  data_bytes,nD,len(iV),len(emitted),rv,byte_pad,len
  (text),ob,nD,len(emitted),len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"=yend"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("emitted_bytes",len(emitted)),("escape_count",rv),(
  "text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rv,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rv,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rv,"archive_pad_bytes":rv,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(emitted),rv,
  line_start_escapes),"trailer_hex":(tuple(iO),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(iV),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(iV),
  "main_block":len(iV),"file_block":len(iV),"crc32":
  crc32,"archive_block_bytes":len(iV)+len(iO),
  "dir_offset":len(iV),"dir_length":nD,"offsets":(len(
  iV),),"header_bytes":iV,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
ox=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
oy=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def d8(payload,alphabet_mode,ho,container_mode):
 alphabet=oy if alphabet_mode=="urlsafe"else ox;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 ko=len(chars);lB=(-ko)%4
 if ho=="none"or container_mode=="padding_excluded":
  nF=0
 else:
  nF=lB
 rq=("".join(chars)+"="*nF).encode()
 return rq,ko,nF
def a0(rq,alphabet_mode):
 alphabet=oy if alphabet_mode=="urlsafe"else ox
 try:
  text=rq.decode("ascii")
 except Exception:
  return None
 qG=text.rstrip("=");nF=len(text)-len(qG)
 if nF>2 or"="in qG:
  return None
 if nF and len(text)%4:
  return None
 if len(qG)%4==1:
  return None
 if any(c not in alphabet for c in qG):
  return None
 padded=qG+"="*((-len(qG))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def ih(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,nF=d8(payload,alphabet_mode,
  ho,container_mode)
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"encoded_data_chars":8*ko,
  "padding_chars":8*nF,"encoded_line_crlfs":8*len(eol)*nD,
  "footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=a0(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"base64",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,len(rq),len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("padding_count",nF),(
  "text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"base64_text":text,"base64_data":payload,"base64_encoded":
  rq}
ov=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
ot=("0123456789ABCDEFGHIJKLMNOPQRSTUV");l6={0:0,1:2,2:4,3:5,4:7,5:8}
ou={0:0,2:6,4:4,5:3,7:1}
def d4(payload,alphabet_mode,ho,container_mode):
 alphabet=ot if alphabet_mode=="hex"else ov;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=l6[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 ko=len(chars);lB=(-ko)%8
 if ho=="none"or container_mode=="padding_excluded":
  nF=0
 else:
  nF=lB
 rq=("".join(chars)+"="*nF).encode()
 return rq,ko,nF
def aW(rq,alphabet_mode):
 alphabet=ot if alphabet_mode=="hex"else ov
 try:
  text=rq.decode("ascii").upper()
 except Exception:
  return None
 qG=text.rstrip("=");nF=len(text)-len(qG)
 if"="in qG:
  return None
 rem=len(qG)%8
 if rem not in ou:
  return None
 if nF and(len(text)%8 or nF!=ou[rem]):
  return None
 if any(c not in alphabet for c in qG):
  return None
 padded=qG+"="*((-len(qG))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def ib(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,nF=d4(payload,alphabet_mode,
  ho,container_mode)
 if label_mode=="lower_encoded":
  rq=rq.lower()
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"encoded_data_chars":8*ko,
  "padding_chars":8*nF,"encoded_line_crlfs":8*len(eol)*nD,
  "footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=aW(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"base32",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,len(rq),len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("padding_count",nF),(
  "text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"base32_text":text,"base32_data":payload,"base32_encoded":
  rq}
_B16="0123456789ABCDEF";jA="0123456789abcdef"
def d0(payload,alphabet_mode,ho,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rq="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rq=" ".join(pairs)
 elif alphabet_mode=="colon":
  rq=":".join(pairs)
 elif alphabet_mode=="0x":
  rq="".join("0x"+p for p in pairs)
 else:
  rq="".join(pairs)
 raw=rq.encode()
 return raw,len(raw),0
def aV(rq,alphabet_mode):
 try:
  text=rq.decode("ascii")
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
 alphabet=jA if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def ia(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,nF=d0(payload,alphabet_mode,
  ho,container_mode)
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"encoded_data_chars":8*ko,
  "padding_chars":8*nF,"encoded_line_crlfs":8*len(eol)*nD,
  "footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=aV(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"base16",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,len(rq),len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("padding_count",nF),(
  "text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"base16_text":text,"base16_data":payload,"base16_encoded":
  rq}
def ea(payload,alphabet_mode):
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
def d9(payload,alphabet_mode,ho,container_mode):
 groups=ea(payload,alphabet_mode)
 if alphabet_mode=="space":
  rq=b" ".join(groups)
 else:
  rq=b"".join(groups)
 return rq,len(rq),0
def a1(rq,alphabet_mode):
 try:
  text=rq.decode("ascii")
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
   if ea(raw,"primary")[0].decode()!=group:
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
def ii(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  iW="<~";iP="~>"
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,nF=d9(payload,alphabet_mode,
  ho,container_mode)
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"encoded_data_chars":8*ko,
  "padding_chars":8*nF,"encoded_line_crlfs":8*len(eol)*nD,
  "footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=a1(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"base85",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,len(rq),len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("padding_count",nF),(
  "text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"base85_text":text,"base85_data":payload,"base85_encoded":
  rq}
ow=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
hL=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
hM=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cw(alphabet_mode):
 if alphabet_mode=="flickr":
  return hL
 if alphabet_mode=="ripple":
  return hM
 return ow
def d6(payload,alphabet_mode,ho,container_mode):
 alpha=cw(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jp="".join(reversed(digits));rq=alpha[0]*zeros+jp
 if alphabet_mode=="space":
  groups=[rq[i:i+8]for i in range(0,len(rq),8)];rq=" ".join(groups)
 raw=rq.encode()
 return raw,len(raw)-zeros,zeros
def aY(rq,alphabet_mode):
 try:
  text=rq.decode("ascii")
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
def ie(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,nF=d6(payload,alphabet_mode,
  ho,container_mode)
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"encoded_data_chars":8*ko,
  "padding_chars":8*nF,"encoded_line_crlfs":8*len(eol)*nD,
  "footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=aY(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"base58",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,len(rq),len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("padding_count",nF),(
  "text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"base58_text":text,"base58_data":payload,"base58_encoded":
  rq}
fZ=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
jD=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
jC=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cx(alphabet_mode):
 if alphabet_mode=="upper":
  return jD
 if alphabet_mode=="lower":
  return jC
 return fZ
def d7(payload,alphabet_mode,ho,container_mode):
 alpha=cx(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jp="".join(reversed(digits));rq=alpha[0]*zeros+jp
 if alphabet_mode=="space":
  groups=[rq[i:i+8]for i in range(0,len(rq),8)];rq=" ".join(groups)
 raw=rq.encode()
 return raw,len(raw)-zeros,zeros
def aZ(rq,alphabet_mode):
 try:
  text=rq.decode("ascii")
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
 alpha=cx(alphabet_mode)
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
def ig(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,nF=d7(payload,alphabet_mode,
  ho,container_mode)
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"encoded_data_chars":8*ko,
  "padding_chars":8*nF,"encoded_line_crlfs":8*len(eol)*nD,
  "footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=aZ(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"base62",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,len(rq),len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("padding_count",nF),(
  "text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"base62_text":text,"base62_data":payload,"base62_encoded":
  rq}
jB=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def d5(payload,alphabet_mode,ho,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jB[d]for d in digits);i+=2
 kO=len(chars);hz=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jB[d]for d in digits);hz=2
 rq="".join(chars)
 if alphabet_mode=="space":
  groups=[rq[j:j+8]for j in range(0,len(rq),8)];rq=" ".join(groups)
  if groups:
   kO+=len(groups)-1
 raw=rq.encode()
 return raw,kO,hz
def aX(rq,alphabet_mode):
 try:
  text=rq.decode("ascii")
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
 if any(c not in jB for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jB.index(c)for c in text];raw=bytearray()
 pv=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pv,3):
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
def ic(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,nF=d5(payload,alphabet_mode,
  ho,container_mode)
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"full_pair_chars":8*ko,
  "final_single_byte_chars":8*nF,"encoded_line_crlfs":8*len(eol)*
  nD,"footer":0 if p4 else 8*len(iP),"footer_crlf":
  0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=aX(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"base45",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,rq.count(b" "),len(iO),len
  (iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("final_single_byte_chars",
  nF),("space_chars",rq.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"base45_text":text,"space_chars":rq.count(b" "),
  "base45_data":payload,"base45_encoded":rq}
jH=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def h4(payload,alphabet_mode,ho,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 nF=(-len(data))%4;padded=data+bytes(nF);chars=[]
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
  chars.extend(jH[d]for d in digits)
 rq="".join(chars)
 if alphabet_mode=="space":
  groups=[rq[j:j+8]for j in range(0,len(rq),8)];rq=" ".join(groups)
 raw=rq.encode()
 return raw,len(raw),nF
def bA(rq,alphabet_mode):
 try:
  text=rq.decode("ascii")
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
 if any(c not in jH for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[jH.index(c)for c in text];raw=bytearray()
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
def qV(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,nF=h4(payload,alphabet_mode,
  ho,container_mode)
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"encoded_chars":8*ko,
  "encoded_line_crlfs":8*len(eol)*nD,"footer":0 if p4 else 8
  *len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=bA(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)<kA:
   ok=False
  if any(hp[kA:]):
   ok=False
  hp=hp[:kA]
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"z85",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,rq.count(b" "),len(iO),len
  (iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("zero_pad_bytes",nF),
  ("space_chars",rq.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"z85_text":text,"space_chars":rq.count(b" "),
  "z85_data":payload,"z85_encoded":rq}
eS=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def eV(mode):
 if mode=="rev_alpha":
  return eS[::-1]
 return eS
def bH(data,mode):
 alpha=eV(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eb(payload,alphabet_mode,ho,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rq,stats=bH(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rq[j:j+8]for j in range(0,len(rq),8)];rq=" ".join(groups)
 raw=rq.encode()
 return raw,len(raw),stats
def a2(rq,alphabet_mode):
 try:
  text=rq.decode("ascii")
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
 alpha=eV(alphabet_mode)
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
 back=bytes(raw);again,_stats=bH(back,alphabet_mode)
 if again!=text:
  return None
 return back
def ij(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats=eb(payload,alphabet_mode,
  ho,container_mode)
 (q8,q9,pair_count,final_n,final_b,nF)=stats
 if line_size:
  lines=[rq[i:i+line_size]for i in range(0,len(rq),line_size)]
 else:
  lines=[rq]if rq else[]
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=b"".join(line+eol for line in lines)
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"encoded_chars":8*ko,
  "encoded_line_crlfs":8*len(eol)*nD,"footer":0 if p4 else 8
  *len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  if not eol:
   gZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nD:
    ok=False
   gZ=b"".join(rows)
  if gZ!=rq:
   ok=False
  hp=a2(gZ,alphabet_mode)
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"base91",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),len(rq),nF,byte_pad,
  len(text),ko,nD,rq.count(b" "),len(iO),len
  (iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",len(rq)),("final_flush_chars",
  nF),("space_chars",rq.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",q8),("chunk14_count",q9),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,len(rq),nF,ko)
  ,"trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"base91_text":text,"space_chars":rq.count(b" "),
  "base91_data":payload,"base91_encoded":rq}
def hY(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=hY(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mc(data,i,cur,limit,mode):
 b=data[i];ln=hY(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def el(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mc(data,i,len(cur),limit,mode)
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
def jW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return el(data,alphabet_mode,line_size,eol)
def dh(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nf):
   return None
  o5=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rf=row[:-1]
   else:
    rf=row
   if rf[-1:]in(b" ",b"\t"):
    return None
   o5.append(rf)
 else:
  o5=[];pos=0
  for j,ln in enumerate(nf):
   rf=body[pos:pos+ln]
   if len(rf)!=ln:
    return None
   pos+=ln
   if j<len(nf)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rf[-1:]in(b" ",b"\t"):
    return None
   o5.append(rf)
  if pos!=len(body):
   return None
 if[len(c)for c in o5]!=nf:
  return None
 text=b"".join(o5)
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
 back=bytes(out);again,_c,_s,_l=el(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def r9(seq,line_size=76,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=jW(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"literal_chars":8*nh,"escaped_triplets"
  :24*mS,"literal_space_tab":8*i2,"escaped_space_tab":24*
  iF,"soft_breaks":8*nF,"soft_break_crlfs":8*len(eol)*
  nF,"final_crlf":8*len(eol)if lines else 0,"footer":0 if p4
  else 8*len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=dh(gZ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"qp",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("soft_breaks",nF),(
  "literal_space_tab",i2),("text_bytes",len(text)),(
  "literal_count",nh),("escaped_count",mS),(
  "escaped_space_tab",iF),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"qp_text":text,"space_chars":i2,"qp_data":payload,
  "qp_encoded":rq}
jF=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
oz=set(b"!$&'()*+,;=")
def gd(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jF:
  return True
 if mode=="subdelims"and byte in oz:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def jV(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gd(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dg(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=jV(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 nF=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],nF,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dg(data,alphabet_mode,line_size,eol)
def cE(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nf):
   return None
  o5=rows
 else:
  o5=[];pos=0
  for ln in nf:
   rf=body[pos:pos+ln]
   if len(rf)!=ln:
    return None
   pos+=ln;o5.append(rf)
  if pos!=len(body):
   return None
 if[len(c)for c in o5]!=nf:
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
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
  elif gd(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qg(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=hX(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"literal_chars":8*nh,"percent_triplets"
  :24*mS,"line_crlfs":8*len(eol)*nF,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if p4 else 8*len(iP),
  "footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=cE(gZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1)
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"pct",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "space_count",i2),("text_bytes",len(text)),("literal_count",
  nh),("escaped_count",mS),("plus_count",iF),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"pct_text":text,"space_chars":i2,"pct_data":
  payload,"pct_encoded":rq}
def gg(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gf(data,mode):
 offset=gg(mode)
 return"".join(chr(offset+byte)for byte in data)
def ek(data,mode):
 mapped=gf(data,mode)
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
def cF(data,mode,line_size,eol):
 raw=ek(data,mode);mapped=gf(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);p6=len(mapped)-basic
 rC=raw.count(b"-");g1=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,p6,rC,g1,nF,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def ge(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cF(data,alphabet_mode,line_size,eol)
def b2(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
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
 offset=gg(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cF(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nL(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=ge(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"punycode_body_chars":8*(ko-
  i2),"delimiter_hyphens":8*i2,"line_crlfs":8*len(eol)*
  nF,"final_crlf":8*len(eol)if lines else 0,"footer":0 if p4
  else 8*len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=b2(gZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"puny",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "delimiter_hyphens",i2),("text_bytes",len(text)),(
  "basic_count",nh),("nonbasic_count",mS),(
  "first_hyphen_pos",iF),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"puny_text":text,"hyphen_chars":i2,"puny_data":
  payload,"puny_encoded":rq}
def gr(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gq(data,mode):
 offset=gr(mode)
 return"".join(chr(offset+byte)for byte in data)
q0=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gn(ch,mode):
 if mode=="optional":
  return ch in q0
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gp(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in q0:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in q0 and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def eq(data,mode):
 mapped=gq(data,mode)
 if mode=="optional":
  return gp(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def j0(raw,mode):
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
def cM(data,mode,line_size,eol):
 raw=eq(data,mode);mapped=gq(data,mode)
 direct=sum(1 for ch in mapped if gn(ch,mode));sp=len(mapped)-direct
 starts,terms=j0(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sp,len(starts),starts[0]if starts else-1,nF,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def go(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cM(data,alphabet_mode,line_size,eol)
def b8(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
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
 offset=gr(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oc(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=go(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"utf7_body_chars":8*(ko-i2-
  lP),"shift_starts":8*i2,"shift_terminators":8*
  lP,"line_crlfs":8*len(eol)*nF,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if p4 else 8*len(iP),
  "footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=b8(gZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"utf7",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "shift_starts",i2),("text_bytes",len(text)),("direct_count",
  nh),("shifted_count",mS),("first_shift_pos",iF),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",lP),("shift_start_positions",n0),(
  "shift_terminator_positions",qL))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"utf7_text":text,"shift_chars":i2,"utf7_data":
  payload,"utf7_encoded":rq}
def gm(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gl(byte,mode):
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
def ep(data,mode):
 return"".join(gl(byte,mode)for byte in data).encode("ascii")
def jZ(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;m4=0;i=0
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
    m4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 mj=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-mj-u_count-m4
 return(mj,u_count,esc,first,m4,tuple(dist),other)
def cL(data,mode,line_size,eol):
 raw=ep(data,mode)
 (mj,u_count,esc,first,m4,dist,other)=jZ(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mj,u_count,esc,first,nF,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,m4,
  dist,other)
 return body,encoded_chars,stats,lines
def gk(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cL(data,alphabet_mode,line_size,eol)
def b7(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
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
 back=bytes(out);again,_c,_s,_l=cL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oa(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=gk(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"backslash_chars":8*nh,"u_chars":8*
  mS,"hex_digit_chars":8*lP,"other_body_chars":8*qL,
  "line_crlfs":8*len(eol)*nF,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=b7(gZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"uesc",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("backslash_count"
  ,nh),("u_count",mS),("first_escape_pos",iF),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lP),("hex_digit_distribution",n0),(
  "other_body_chars",qL))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"uesc_text":text,"escape_chars":i2,"uesc_data":
  payload,"uesc_encoded":rq}
def f7(byte,mode):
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
def eg(data,mode):
 return"".join(f7(byte,mode)for byte in data).encode("ascii")
def e1(mode):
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
def jO(raw,mode):
 dist=[0]*16;ent=0;first= -1;m4=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=e1(mode);i=0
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
     m4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-m4-semi
 return(amp,hash_count,ent,first,m4,tuple(dist),other,x_count,semi
  )
def cC(data,mode,line_size,eol):
 raw=eg(data,mode)
 (amp,hash_count,ent,first,m4,dist,other,x_count,semi)=jO(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,nF,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,m4,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def f6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cC(data,alphabet_mode,line_size,eol)
def bZ(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e1(mode)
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
 back=bytes(out);again,_c,_s,_l=cC(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def m3(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=f6(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,x_count,
  lI)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"ampersand_chars":8*nh,"hash_chars":8*
  mS,"x_chars":8*x_count,"hex_digit_chars":8*lP,
  "semicolon_chars":8*lI,"other_body_chars":8*qL,
  "line_crlfs":8*len(eol)*nF,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=bZ(gZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"hent",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "entity_count",i2),("text_bytes",len(text)),("ampersand_count"
  ,nh),("hash_count",mS),("first_entity_pos",iF),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lP),("hex_digit_distribution",n0),(
  "other_body_chars",qL),("x_count",x_count),("semicolon_count",
  lI),("body_chars",ko))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"hent_text":text,"entity_chars":i2,"hent_data":
  payload,"hent_encoded":rq}
def hS(byte,mode):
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
def eW(data,mode):
 return"".join(hS(byte,mode)for byte in data).encode("ascii")
def f5(mode):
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
def l8(raw,mode):
 dist=[0]*16;ent=0;first= -1;m4=0;mj=0;rH=0;space=0
 pat=f5(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mj+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));rH+=lead
   for c in digits:
    m4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mj-m4-space
 return(mj,rH,ent,first,m4,tuple(dist),other,space,
  m4-rH)
def c8(data,mode,line_size,eol):
 raw=eW(data,mode)
 (mj,rH,ent,first,m4,dist,other,space,qt)=l8(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mj,rH,ent,first,nF,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,m4,
  dist,other,space,qt)
 return body,encoded_chars,stats,lines
def hR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c8(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f5(mode)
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
 back=bytes(out);again,_c,_s,_l=c8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o9(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=hR(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,x_count,
  lI)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"backslash_chars":8*nh,
  "leading_zero_hex_digit_chars":8*mS,"other_hex_digit_chars":8*
  lI,"space_chars":8*x_count,"other_body_chars":8*qL,
  "line_crlfs":8*len(eol)*nF,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=cz(gZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"css",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("backslash_count"
  ,nh),("leading_zero_hex_digit_count",mS),(
  "first_escape_pos",iF),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lP),(
  "hex_digit_distribution",n0),("other_body_chars",qL),(
  "space_count",x_count),("other_hex_digit_count",lI),(
  "body_chars",ko))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"css_text":text,"escape_chars":i2,"css_data":
  payload,"css_encoded":rq}
def jS(byte,mode):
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
def ga(data,mode):
 return"".join(jS(byte,mode)for byte in data).encode("ascii")
def hV(mode):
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
def oM(raw,mode):
 dist=[0]*16;ent=0;first= -1;m4=0;mj=0;u_count=0;brace=0;mU=0
 pat=hV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mj+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mU+=1
   for c in digits:
    m4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mj-u_count-brace-m4
 return(mj,u_count,ent,first,m4,tuple(dist),other,brace,
  mU)
def eh(data,mode,line_size,eol):
 raw=ga(data,mode)
 (mj,u_count,ent,first,m4,dist,other,brace,mU)=oM(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mj,u_count,ent,first,nF,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,m4,
  dist,other,brace,mU)
 return body,encoded_chars,stats,lines
def jR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eh(data,alphabet_mode,line_size,eol)
def de(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hV(mode)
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
 back=bytes(out);again,_c,_s,_l=eh(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rF(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=jR(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,x_count,
  lI)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"backslash_chars":8*nh,"u_chars":8*
  mS,"brace_chars":8*x_count,"hex_digit_chars":8*lP,
  "other_body_chars":8*qL,"line_crlfs":8*len(eol)*nF,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if p4 else 8*
  len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=de(gZ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"js",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("backslash_count"
  ,nh),("u_count",mS),("first_escape_pos",iF),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lP),("hex_digit_distribution",n0),(
  "other_body_chars",qL),("brace_count",x_count),(
  "first_hex_digit_one_count",lI),("body_chars",ko))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"js_text":text,"escape_chars":i2,"js_data":payload
  ,"js_encoded":rq}
def e8(byte,mode):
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
def dn(data,mode):
 return"".join(e8(byte,mode)for byte in data).encode("ascii")
def en(mode):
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
def hZ(raw,mode):
 dist=[0]*16;ent=0;first= -1;m4=0;mj=0;x_count=0;brace=0;mU=0
 pat=en(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mj+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mU+=1
   for c in digits:
    m4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mj-x_count-brace-m4
 return(mj,x_count,ent,first,m4,tuple(dist),other,brace,
  mU)
def b4(data,mode,line_size,eol):
 raw=dn(data,mode)
 (mj,x_count,ent,first,m4,dist,other,brace,mU)=hZ(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mj,x_count,ent,first,nF,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,m4,
  dist,other,brace,mU)
 return body,encoded_chars,stats,lines
def e7(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b4(data,alphabet_mode,line_size,eol)
def bQ(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=en(mode)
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
 back=bytes(out);again,_c,_s,_l=b4(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lF(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=e7(payload,alphabet_mode,
  line_size,eol)
 (nh,mS,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,x_count,
  lI)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"backslash_chars":8*nh,"x_chars":8*
  mS,"brace_chars":8*x_count,"hex_digit_chars":8*lP,
  "other_body_chars":8*qL,"line_crlfs":8*len(eol)*nF,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if p4 else 8*
  len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=bQ(gZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"regex",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("backslash_count"
  ,nh),("x_count",mS),("first_escape_pos",iF),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lP),("hex_digit_distribution",n0),(
  "other_body_chars",qL),("brace_count",x_count),(
  "first_hex_digit_one_count",lI),("body_chars",ko))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"regex_text":text,"escape_chars":i2,"regex_data":
  payload,"regex_encoded":rq}
dW={}
def qY(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def fY(packed_bytes,n,coder="lzma2",nB="identifiers",bcj
 =False,iH=False,files=1,folders=None,fu=None,
 g2=None):
 if folders is None:
  folders=1;fu=[packed_bytes];g2=[n]
 pack=(1+qY(0)+qY(folders)+1+sum(qY(x)for x in
  fu)+1+1+4*folders+1)
 if coder=="lzma1":
  gN=1+3+qY(5)+5
 elif coder=="copy":
  gN=1+1
 else:
  gN=1+1+qY(1)+1
 if bcj:
  gN+=1+4
 unpack=(1+1+qY(folders)+1+folders*(qY(2 if bcj else 1)+
  gN)+1+sum(qY(x)for x in g2)+(qY(n)if bcj
  else 0)+1+1+4*folders+1)
 if nB=="none":
  name_prop=0;name_bytes=0
 elif nB=="x":
  name_bytes=4;name_prop=1+qY(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+qY(1+24*files)+1+24*files
 kH=(1+qY(files)+name_prop+(32 if iH else 0)+1)
 total=1+1+pack+unpack+1+kH+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":kH,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jm(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,ju=False,qo=4,coder="lzma2",
 container_mode="primary",nB="identifiers",solid=None,bcj=False,
 iH=False):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 wlit=max(1,mq(v))if v else 0
 mL=chunk_size if coder=="lzma2"else max(1,n)
 kf=[seq[i:i+mL]for i in range(0,n,mL)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;cY=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;dF=0;hn=0
 packed_bits=0;kn=0;decoded=[];ok=True;fu=[]
 for ci,chunk in enumerate(kf):
  base=ci*mL;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;iU=0;counts["uncompressed_chunk"]+=1
   kn+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kn))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hn+=pad;packed_bits+=payload+pad
   fu.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,iU,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=jU(chunk,i,window,max_len,overlap,ju)
   gX=ell<min_match
   if lazy and not gX and i+1<m:
    pm,_dn=jU(chunk,i+1,window,max_len,overlap,ju)
    if pm>=ell+1:
     gX=True
   if gX:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qo>0 else[];tokens=[];lQ=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pH=mq(ell)
    if qo>0 and arg in ring:
     slot=ring.index(arg);charge=4+pH;tkind="rep_match"
    else:
     slot= -1;charge=20+pH;tkind="explicit_match"
    if qo>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qo:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lQ+=charge
  if coder=="lzma1":
   choice="lzma";iU=0;payload=lQ+32;pad=(-payload)%8;sm=0
   reset="lzma1"
  else:
   he=lQ+32;pT=(-he)%8;eQ=m*wlit
   lT=(-eQ)%8
   if 48+he+pT<=24+eQ+lT:
    choice="lzma"
   else:
    choice="uncompressed"
   sm=(24+eQ+lT-(48+he+pT))
   if choice=="lzma":
    iU=48;payload=he;pad=pT;reset="dict+state+props"
   else:
    iU=24;payload=eQ;pad=lT;reset="uncompressed"
    sm= -sm
  chunk_headers+=iU;hn+=pad;packed_bits+=iU+payload+pad
  fu.append((iU+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iU,payload,pad,sm))
  if choice=="lzma":
   cY+=lQ;dF+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    kn+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kn))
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
   uncomp_bits+=payload;kn+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kn))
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
 if solid=="nonsolid"and len(kf)>1:
  end_control=8*len(kf)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=fY(packed_bytes,n,coder=coder,nB=nB,bcj=
   bcj,iH=iH,files=files,folders=len(kf)or 1,
   fu=fu or[0],g2=[len(c)for c in
   kf]or[0])
 else:
  meta=fY(packed_bytes,n,coder=coder,nB=nB,bcj=
   bcj,iH=iH,files=files)
 signature=256;fD=8*meta["bytes"]
 if container_mode=="encoded_header":
  rz=meta["bytes"];fx=24+8*rz+8
  enc=fY(fx//8,rz);mO=1+enc["pack"]+enc["unpack"]+1
  fD=8*mO+fx
  meta=dict(meta,bytes=mO,encoded_header_packed=fx)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fD=0
 elif container_mode=="no_container":
  signature=0;fD=0
 fR=cY+uncomp_bits
 split={"signature":signature,"metadata":fD,"chunk_headers":
  chunk_headers,"tokens":fR,"end_marker":dF,
  "padding":hn,"end_control":end_control}
 total=sum(split.values());payload=fR+dF;header=total-payload
 fixed=total-fR
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kf),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dW={}
def fa(byte,mode):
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
def do(data,mode):
 return"".join(fa(byte,mode)for byte in data).encode("ascii")
def eo(mode):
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
def h0(raw,mode):
 dist=[0]*16;ent=0;first= -1;m4=0;dollar=0;quote=0;mj=0;u_count=0
 zero=0;one=0;pat=eo(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mj+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    m4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mj-u_count-zero-one-m4
 return(dollar,quote,mj,u_count,zero,one,ent,first,m4,tuple
  (dist),other)
def b5(data,mode,line_size,eol):
 raw=do(data,mode)
 (dollar,quote,mj,u_count,zero,one,ent,first,m4,dist,other)\
  =h0(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mj,u_count,zero,one,ent,first,nF,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,m4,dist,other)
 return body,encoded_chars,stats,lines
def e9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b5(data,alphabet_mode,line_size,eol)
def bR(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eo(mode)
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
 back=bytes(out);again,_c,_s,_l=b5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lK(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=e9(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nh,u_count,zero_count,one_count,
  i2,iF,nF,jM,max_line_len,mean_line_len
  ,lP,n0,qL)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nh,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  lP,"other_body_chars":8*qL,"line_crlfs":8*len(eol)*
  nF,"final_crlf":8*len(eol)if lines else 0,"footer":0 if p4
  else 8*len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=bR(gZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"shell",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nh)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",iF),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lP),(
  "hex_digit_distribution",n0),("other_body_chars",qL),(
  "body_chars",ko))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"shell_text":text,"escape_chars":i2,"shell_data":
  payload,"shell_encoded":rq}
f1=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def e5(byte,mode):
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
def df(data,mode):
 return"".join(e5(byte,mode)for byte in data).encode("ascii")
def ej(mode):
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
def hW(raw,mode):
 lz=mode in f1;dist=[0]*(8 if lz else 16);ent=0;first= -1
 dollar=0;quote=0;mj=0;u_count=0;x_count=0;i7=0;m4=0
 pat=ej(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mj+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lz:
    i7+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    m4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mj-u_count-x_count-i7-m4
 return(dollar,quote,mj,u_count,x_count,i7,ent,first,
  m4,tuple(dist),other)
def b1(data,mode,line_size,eol):
 raw=df(data,mode)
 (dollar,quote,mj,u_count,x_count,i7,ent,first,m4,
  dist,other)=hW(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=e5(byte,mode).encode("ascii")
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
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mj,u_count,x_count,i7,ent,first,
  nF,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,m4,dist,other)
 return body,encoded_chars,stats,lines
def e4(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b1(data,alphabet_mode,line_size,eol)
def bL(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ej(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in f1:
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
 back=bytes(out);again,_c,_s,_l=b1(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ly(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=e4(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nh,u_count,x_count,octal_digit_count,
  i2,iF,nF,jM,max_line_len,mean_line_len
  ,lP,n0,qL)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nh,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lP,"other_body_chars":8*qL,"line_crlfs":8*len(eol)*
  nF,"final_crlf":8*len(eol)if lines else 0,"footer":0 if p4
  else 8*len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=bL(gZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"octal",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nh)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iF),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lP),("digit_distribution",n0),("other_body_chars",
  qL),("body_chars",ko))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"octal_text":text,"escape_chars":i2,"octal_data":
  payload,"octal_encoded":rq}
cv=("octalesc",)
def hU(byte,mode):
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
def e2(data,mode):
 return"".join(hU(byte,mode)for byte in data).encode("ascii")
def f8(mode):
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
def ma(raw,mode):
 lz=mode in cv;dist=[0]*(8 if lz else 16);ent=0
 first= -1;dollar=0;quote=0;mj=0;u_count=0;x_count=0;i7=0;m4=0
 pat=f8(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mj+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lz:
    i7+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    m4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mj-u_count-x_count-i7-m4
 return(dollar,quote,mj,u_count,x_count,i7,ent,first,
  m4,tuple(dist),other)
def dc(data,mode,line_size,eol):
 raw=e2(data,mode)
 (dollar,quote,mj,u_count,x_count,i7,ent,first,m4,
  dist,other)=ma(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=hU(byte,mode).encode("ascii")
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
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mj,u_count,x_count,i7,ent,first,
  nF,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,m4,dist,other)
 return body,encoded_chars,stats,lines
def hT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dc(data,alphabet_mode,line_size,eol)
def cD(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f8(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cv:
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
 back=bytes(out);again,_c,_s,_l=dc(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def py(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=hT(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nh,u_count,x_count,octal_digit_count,
  i2,iF,nF,jM,max_line_len,mean_line_len
  ,lP,n0,qL)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nh,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lP,"other_body_chars":8*qL,"line_crlfs":8*len(eol)*
  nF,"final_crlf":8*len(eol)if lines else 0,"footer":0 if p4
  else 8*len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=cD(gZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"hex",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nh)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iF),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lP),("digit_distribution",n0),("other_body_chars",
  qL),("body_chars",ko))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"hex_text":text,"escape_chars":i2,"hex_data":
  payload,"hex_encoded":rq}
eT=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bp=("octalesc",)
def ee(byte,mode):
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
def cy(data,mode):
 return"".join(ee(byte,mode)for byte in data).encode("ascii")
def c6(mode):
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
def ec(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def f3(raw,mode):
 io=mode in eT;lz=mode in bp
 if io:
  dist=[0]*2
 elif lz:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;mj=0;zero_count=0;x_count=0
 i7=0;m4=0;gG=0;pat=c6(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ec(m,mode);b_count+=token.count(98)
   mj+=token.count(92);x_count+=token.count(120)
   if io:
    gG+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lz:
    i7+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    m4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-mj-zero_count-x_count-i7\
  -m4
 return(b_count,one_count,mj,zero_count,x_count,i7,ent,
  first,m4,tuple(dist),other,gG)
def bI(data,mode,line_size,eol):
 raw=cy(data,mode)
 (b_count,one_count,mj,zero_count,x_count,i7,ent,first,
  m4,dist,other,gG)=f3(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ee(byte,mode).encode("ascii")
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
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,mj,zero_count,x_count,i7,ent,
  first,nF,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,m4,dist,other,gG)
 return body,encoded_chars,stats,lines
def ed(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bI(data,alphabet_mode,line_size,eol)
def bq(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=c6(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ec(m,mode)
   if mode in eT:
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
def im(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=ed(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nh,zero_count,x_count,octal_digit_count,
  i2,iF,nF,jM,max_line_len,mean_line_len
  ,lP,n0,qL,binary_digit_count)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nh,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*lP,"other_body_chars":8*qL,
  "line_crlfs":8*len(eol)*nF,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if p4 else 8*len(iP),"footer_crlf":0 if
  p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=bq(gZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"binary",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nh),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",iF),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lP),(
  "digit_distribution",n0),("other_body_chars",qL),(
  "body_chars",ko),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"binary_text":text,"escape_chars":i2,"binary_data"
  :payload,"binary_encoded":rq}
dS=("primary","boundary","check","minimal","chrprint")
ba=("primary","boundary","check","minimal","chrprint",
 "dent")
a5=("binesc",);bb=("octalesc",)
def db(byte,mode):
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
def bX(data,mode):
 return"".join(db(byte,mode)for byte in data).encode("ascii"
  )
def cA(mode):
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
def c9(m,mode):
 return m.group(1)
def eX(raw,mode):
 gT=mode in ba;io=mode in a5
 lz=mode in bb
 if gT:
  dist=[0]*10
 elif io:
  dist=[0]*2
 elif lz:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;mj=0;binary_digit_count=0
 x_count=0;i7=0;m4=0;pat=cA(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=c9(m,mode);d_count+=token.count(100)
   mj+=token.count(92);x_count+=token.count(120)
   if gT:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif io:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif lz:
    i7+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    m4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-mj-binary_digit_count-x_count\
  -i7-m4
 total_digit_count=decimal_digit_count+binary_digit_count+i7+m4
 return(d_count,decimal_digit_count,mj,binary_digit_count,x_count,
  i7,ent,first,m4,tuple(dist),other,total_digit_count)
def br(data,mode,line_size,eol):
 raw=bX(data,mode)
 (d_count,decimal_digit_count,mj,binary_digit_count,x_count,
  i7,ent,first,m4,dist,other,total_digit_count)=eX(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=db(byte,mode).encode("ascii")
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
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,mj,binary_digit_count,x_count,
  i7,ent,first,nF,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,m4,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def da(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return br(data,alphabet_mode,line_size,eol)
def bh(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cA(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=c9(m,mode)
   if mode in dS:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a5:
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
 back=bytes(out);again,_c,_s,_l=br(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def gS(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=da(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nh,binary_digit_count,x_count,
  octal_digit_count,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,
  total_digit_count)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nh,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lP,"other_body_chars":8*
  qL,"line_crlfs":8*len(eol)*nF,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if p4 else 8*len(iP),
  "footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=bh(gZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"decimal",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nh),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iF),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lP),("digit_distribution",
  n0),("other_body_chars",qL),("body_chars",ko),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"decimal_text":text,"escape_chars":i2,
  "decimal_data":payload,"decimal_encoded":rq}
dZ=("primary","boundary","check","minimal","chrprint")
bf=("primary","boundary","check","minimal","chrprint")
aU=("descesc","dent");a7=("binesc",)
bg=("octalesc",)
def dp(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cJ(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dr(byte,mode):
 if mode=="minimal":
  return"\\t"+cJ(byte)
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
  return"\\t"+dp(byte)
 return"\\t"+dp(byte)
def b6(data,mode):
 return"".join(dr(byte,mode)for byte in data).encode("ascii"
  )
def cK(mode):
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
def bS(m,mode):
 return m.group(1)
def fc(raw,mode):
 hF=mode in bf
 gT=mode in aU
 io=mode in a7;lz=mode in bg
 if hF:
  dist=[0]*3
 elif gT:
  dist=[0]*10
 elif io:
  dist=[0]*2
 elif lz:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;mj=0;decimal_digit_count=0
 x_count=0;i7=0;m4=0;pat=cK(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bS(m,mode)
   t_count+=token.count(116);mj+=token.count(92);x_count+=token.count(120)
   if hF:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gT:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif io:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lz:
    i7+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    m4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-mj-decimal_digit_count\
  -x_count-i7-m4
 total_digit_count=ternary_digit_count+decimal_digit_count+i7+m4
 return(t_count,ternary_digit_count,mj,decimal_digit_count,x_count
  ,i7,ent,first,m4,tuple(dist),other,total_digit_count)
def bz(data,mode,line_size,eol):
 raw=b6(data,mode)
 (t_count,ternary_digit_count,mj,decimal_digit_count,x_count,
  i7,ent,first,m4,dist,other,total_digit_count)=fc(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dr(byte,mode).encode("ascii")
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
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,mj,decimal_digit_count,x_count
  ,i7,ent,first,nF,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,m4,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dq(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bz(data,alphabet_mode,line_size,eol)
def bn(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cK(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bS(m,mode)
   if mode in dZ:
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
 back=bytes(out);again,_c,_s,_l=bz(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hE(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=dq(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nh,decimal_digit_count,x_count,
  octal_digit_count,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,
  total_digit_count)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nh,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lP,"other_body_chars":8*
  qL,"line_crlfs":8*len(eol)*nF,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if p4 else 8*len(iP),
  "footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=bn(gZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"ternary",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nh),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iF),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lP),("digit_distribution",
  n0),("other_body_chars",qL),("body_chars",ko),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"ternary_text":text,"escape_chars":i2,
  "ternary_data":payload,"ternary_encoded":rq}
bW=("primary","boundary","check","minimal","chrprint")
aN=("primary","boundary","check","minimal",
 "chrprint")
aH=("ternesc",);aG=("descesc","dent")
aL=("binesc",);aO=("octalesc",)
def bM(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bw(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aB(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bO(byte,mode):
 if mode=="minimal":
  return"\\q"+bw(byte)
 if mode=="ternesc":
  return"\\t"+aB(byte)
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
  return"\\q"+bM(byte)
 return"\\q"+bM(byte)
def bl(data,mode):
 return"".join(bO(byte,mode)for byte in data).encode(
  "ascii")
def bx(mode):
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
def cG(raw,mode):
 dM=mode in aN
 hF=mode in aH
 gT=mode in aG
 io=mode in aL
 lz=mode in aO
 if dM:
  dist=[0]*4
 elif hF:
  dist=[0]*3
 elif gT:
  dist=[0]*10
 elif io:
  dist=[0]*2
 elif lz:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;mj=0;ternary_digit_count=0
 x_count=0;i7=0;m4=0;pat=bx(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a9(m,mode)
   q_count+=token.count(113);mj+=token.count(92);x_count+=token.count(120)
   if dM:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hF:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gT:
    for c in digits:
     dist[c-48]+=1
   elif io:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lz:
    i7+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    m4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-mj-ternary_digit_count\
  -x_count-i7-m4
 total_digit_count=quaternary_digit_count+ternary_digit_count+i7\
  +m4
 return(q_count,quaternary_digit_count,mj,ternary_digit_count,
  x_count,i7,ent,first,m4,tuple(dist),other,
  total_digit_count)
def a4(data,mode,line_size,eol):
 raw=bl(data,mode)
 (q_count,quaternary_digit_count,mj,ternary_digit_count,x_count,
  i7,ent,first,m4,dist,other,total_digit_count)=cG(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bO(byte,mode).encode("ascii")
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
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,mj,ternary_digit_count,
  x_count,i7,ent,first,nF,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,m4,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a4(data,alphabet_mode,line_size,eol)
def aQ(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bx(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a9(m,mode)
   if mode in bW:
    value=int(digits,4)
   elif mode in aH:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aL:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aO:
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
 back=bytes(out);again,_c,_s,_l=a4(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dL(seq,line_size=64,alphabet_mode="primary",ho
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=bN(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nh,ternary_digit_count,x_count,
  octal_digit_count,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,
  total_digit_count)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nh,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lP,
  "other_body_chars":8*qL,"line_crlfs":8*len(eol)*nF,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if p4 else 8*
  len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=aQ(gZ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"quaternary",data_mode,n,8*len(iV),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nh),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iF),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lP),("digit_distribution",
  n0),("other_body_chars",qL),("body_chars",ko),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"quaternary_text":text,"escape_chars":i2,
  "quaternary_data":payload,"quaternary_encoded":rq}
dX=("primary","boundary","check","minimal","chrprint")
bc=("primary","boundary","check","minimal","chrprint")
aI=("quatesc",);aT=("ternesc",)
aS=("descesc","dent");a6=("binesc",)
be=("octalesc",)
def di(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cH(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aC(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aR(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dk(byte,mode):
 if mode=="minimal":
  return"\\5"+cH(byte)
 if mode=="quatesc":
  return"\\q"+aC(byte)
 if mode=="ternesc":
  return"\\t"+aR(byte)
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
  return"\\5"+di(byte)
 return"\\5"+di(byte)
def b3(data,mode):
 return"".join(dk(byte,mode)for byte in data).encode("ascii"
  )
def cI(mode):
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
def bP(m,mode):
 return m.group(1)
def e6(raw,mode):
 hu=mode in bc
 dM=mode in aI
 hF=mode in aT
 gT=mode in aS
 io=mode in a6;lz=mode in be
 if hu:
  dist=[0]*5
 elif dM:
  dist=[0]*4
 elif hF:
  dist=[0]*3
 elif gT:
  dist=[0]*10
 elif io:
  dist=[0]*2
 elif lz:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;mj=0
 quaternary_digit_count=0;x_count=0;i7=0;m4=0
 pat=cI(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bP(m,mode)
   if hu:
    five_count+=token.count(53)
   mj+=token.count(92);x_count+=token.count(120)
   if hu:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif dM:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hF:
    for c in digits:
     dist[c-48]+=1
   elif gT:
    for c in digits:
     dist[c-48]+=1
   elif io:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lz:
    i7+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    m4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-mj-quaternary_digit_count\
  -x_count-i7-m4
 total_digit_count=senary_digit_count+quaternary_digit_count+i7+m4
 return(five_count,senary_digit_count,mj,quaternary_digit_count,
  x_count,i7,ent,first,m4,tuple(dist),other,
  total_digit_count)
def by(data,mode,line_size,eol):
 raw=b3(data,mode)
 (five_count,senary_digit_count,mj,quaternary_digit_count,x_count,
  i7,ent,first,m4,dist,other,total_digit_count)=e6(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dk(byte,mode).encode("ascii")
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
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,mj,quaternary_digit_count,
  x_count,i7,ent,first,nF,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,m4,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dj(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return by(data,alphabet_mode,line_size,eol)
def bm(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cI(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bP(m,mode)
   if mode in dX:
    value=int(digits,5)
   elif mode in aI:
    value=int(digits,4)
   elif mode in aT:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a6:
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
 back=bytes(out);again,_c,_s,_l=by(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ht(seq,line_size=64,alphabet_mode="primary",ho=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=dj(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nh,quaternary_digit_count,x_count,
  octal_digit_count,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,
  total_digit_count)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nh,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lP,
  "other_body_chars":8*qL,"line_crlfs":8*len(eol)*nF,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if p4 else 8*
  len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=bm(gZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"quinary",data_mode,n,8*len(iV),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nh),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iF),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lP),("digit_distribution",n0),("other_body_chars",
  qL),("body_chars",ko),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"quinary_text":text,"escape_chars":i2,
  "quinary_data":payload,"quinary_encoded":rq}
bG=("primary","boundary","check","minimal","chrprint")
aJ=("primary","boundary","check","minimal",
 "chrprint")
ag=("hexaesc",)
ac=("pentaesc",)
ad=("tetraesc",);ao=("triesc",)
am=("duoesc",);at=("unesc",)
aE=("nonesc",);ar=("octesc",)
an=("septesc",);aF=("senesc",)
ax=("quinesc",);ah=("quatesc",)
ay=("ternesc",);aw=("descesc","dent")
aD=("binesc",);aK=("octalesc",)
def bs(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def bj(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(2):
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
def al(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def aq(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def az(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def ap(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def ak(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aA(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def au(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def af(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bu(byte,mode):
 if mode=="minimal":
  return"\\e"+bj(byte)
 if mode=="hexaesc":
  return"\\h"+ae(byte)
 if mode=="pentaesc":
  return"\\p"+aa(byte)
 if mode=="tetraesc":
  return"\\q"+ab(byte)
 if mode=="triesc":
  return"\\t"+al(byte)
 if mode=="duoesc":
  return"\\d"+ai(byte)
 if mode=="unesc":
  return"\\u"+aq(byte)
 if mode=="nonesc":
  return"\\9"+az(byte)
 if mode=="octesc":
  return"\\8"+ap(byte)
 if mode=="septesc":
  return"\\7"+ak(byte)
 if mode=="senesc":
  return"\\6"+aA(byte)
 if mode=="quinesc":
  return"\\5"+au(byte)
 if mode=="quatesc":
  return"\\q"+af(byte)
 if mode=="ternesc":
  return"\\t"+av(byte)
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
  return"\\e"+bs(byte)
 return"\\e"+bs(byte)
def a8(data,mode):
 return"".join(bu(byte,mode)for byte in data).encode(
  "ascii")
def bk(mode):
 if mode=="minimal":
  return re.compile(rb"\\e(0|[1-9ABCDEFG][0-9ABCDEFG]{0,1})")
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
 return re.compile(rb"\\e([0-9ABCDEFG]{2})")
def a3(m,mode):
 return m.group(1)
def b0(raw,mode):
 cQ=mode in aJ
 dH=mode in ag
 cU=mode in ac
 cX=mode in ad
 eN=mode in ao
 ez=mode in am
 fU=mode in at
 i6=mode in aE
 fF=mode in ar
 eK=mode in an
 jj=mode in aF
 hu=mode in ax
 dM=mode in ah
 hF=mode in ay
 gT=mode in aw
 io=mode in aD
 lz=mode in aK
 if cQ:
  dist=[0]*17
 elif dH:
  dist=[0]*16
 elif cU:
  dist=[0]*15
 elif cX:
  dist=[0]*14
 elif eN:
  dist=[0]*13
 elif ez:
  dist=[0]*12
 elif fU:
  dist=[0]*11
 elif i6:
  dist=[0]*9
 elif fF:
  dist=[0]*8
 elif eK:
  dist=[0]*7
 elif jj:
  dist=[0]*6
 elif hu:
  dist=[0]*5
 elif dM:
  dist=[0]*4
 elif hF:
  dist=[0]*3
 elif gT:
  dist=[0]*10
 elif io:
  dist=[0]*2
 elif lz:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;e_count=0;heptadecary_digit_count=0;mj=0
 hexadecary_digit_count=0;x_count=0;i7=0;m4=0
 pat=bk(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a3(m,mode)
   if cQ:
    e_count+=token.count(101)
   mj+=token.count(92);x_count+=token.count(120)
   if cQ:
    heptadecary_digit_count+=len(digits)
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dH:
    hexadecary_digit_count+=len(digits)
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cU:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif cX:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif eN:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif ez:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif fU:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif i6:
    for c in digits:
     dist[c-48]+=1
   elif fF:
    for c in digits:
     dist[c-48]+=1
   elif eK:
    for c in digits:
     dist[c-48]+=1
   elif jj:
    for c in digits:
     dist[c-48]+=1
   elif hu:
    for c in digits:
     dist[c-48]+=1
   elif dM:
    for c in digits:
     dist[c-48]+=1
   elif hF:
    for c in digits:
     dist[c-48]+=1
   elif gT:
    for c in digits:
     dist[c-48]+=1
   elif io:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lz:
    i7+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    m4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-e_count-heptadecary_digit_count-mj-hexadecary_digit_count\
  -x_count-i7-m4
 total_digit_count=heptadecary_digit_count+hexadecary_digit_count+i7\
  +m4
 return(e_count,heptadecary_digit_count,mj,hexadecary_digit_count,
  x_count,i7,ent,first,m4,tuple(dist),other,
  total_digit_count)
def aP(data,mode,line_size,eol):
 raw=a8(data,mode)
 (e_count,heptadecary_digit_count,mj,hexadecary_digit_count,
  x_count,i7,ent,first,m4,dist,other,total_digit_count)=b0(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bu(byte,mode).encode("ascii")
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
 nF=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(e_count,heptadecary_digit_count,mj,hexadecary_digit_count,
  x_count,i7,ent,first,nF,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,m4,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bt(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aP(data,alphabet_mode,line_size,eol)
def aM(body,mode,line_size,eol,nf):
 if not body:
  return b""if not nf else None
 o5=[];pos=0
 for idx,ln in enumerate(nf):
  rf=body[pos:pos+ln]
  if len(rf)!=ln:
   return None
  pos+=ln;o5.append(rf)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in o5:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(o5)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bk(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a3(m,mode)
   if mode in bG:
    value=int(digits,17)
   elif mode in ag:
    value=int(digits,16)
   elif mode in ac:
    value=int(digits,15)
   elif mode in ad:
    value=int(digits,14)
   elif mode in ao:
    value=int(digits,13)
   elif mode in am:
    value=int(digits,12)
   elif mode in at:
    value=int(digits,11)
   elif mode in aE:
    value=int(digits,9)
   elif mode in ar:
    value=int(digits,8)
   elif mode in an:
    value=int(digits,7)
   elif mode in aF:
    value=int(digits,6)
   elif mode in ax:
    value=int(digits,5)
   elif mode in ah:
    value=int(digits,4)
   elif mode in ay:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aD:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aK:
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
 back=bytes(out);again,_c,_s,_l=aP(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def cP(seq,line_size=64,alphabet_mode="primary",
 ho="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gi(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mq(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  n3=(data_bits+7)//8;data_bytes=dict_bytes+n3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(n3*8-data_bits)).to_bytes(n3,"big")if n3 else b""
  else:
   sym=bytes(n3)
  payload=dictionary+sym;byte_pad=n3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iW=(f"-----begin {member_name}-----")
  iP=(f"-----end {member_name}-----")
 else:
  iW=(f"-----BEGIN {member_name}-----")
  iP=(f"-----END {member_name}-----")
 iV=iW.encode()+eol;iO=iP.encode()+eol
 rq,ko,stats,lines=bt(payload,alphabet_mode
  ,line_size,eol)
 (e_count,heptadecary_digit_count,nh,hexadecary_digit_count,
  x_count,octal_digit_count,i2,iF,nF,jM,
  max_line_len,mean_line_len,lP,n0,qL,
  total_digit_count)=stats
 nD=len(lines)
 p4=container_mode in("no_header_footer","header_footer_excluded")
 kM=b""if p4 else iV
 kN=b""if p4 else iO;body=rq+(eol if lines else b"")
 text=kM+body+kN
 split={"header":0 if p4 else 8*len(iW),"header_crlf":0 if
  p4 else 8*len(eol),"e_chars":8*e_count,"heptadecary_digit_chars":
  8*heptadecary_digit_count,"backslash_chars":8*nh,
  "hexadecary_digit_chars":8*hexadecary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lP,
  "other_body_chars":8*qL,"line_crlfs":8*len(eol)*nF,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if p4 else 8*
  len(iP),"footer_crlf":0 if p4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hr=data_bits;iU=total-hr;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not p4:
   if not raw.startswith(iV):
    ok=False
   raw=raw[len(iV):]
   if not raw.endswith(iO):
    ok=False
   raw=raw[:len(raw)-len(iO)]if iO else raw
  gZ=raw
  if gZ!=body:
   ok=False
  hp=aM(gZ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hp is None:
   ok=False;hp=b""
  kA=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hp)!=kA:
   ok=False
  if alphabet_mode=="check":
   if len(hp)<4:
    ok=False;hp=b""
   else:
    body,chk=(hp[:-4],hp[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hp=body
  if hp!=payload:
   ok=False
  if len(hp)!=data_bytes:
   ok=False
  fork=hp
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eM=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eM-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kn=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kn+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kn))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iU/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iU\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nI=((0,n,"heptadecary",data_mode,n,8*len(iV),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(iW,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nD,len(iV),ko,nF,byte_pad,len
  (text),ko,nD,i2,len(iO),len(
  iO),len(text),line_size,data_mode,len(iV),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iW.encode()),tuple(iP.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iV)),("data_bytes",data_bytes),("lines",
  nD),("encoded_chars",ko),("line_breaks",nF),(
  "escape_count",i2),("text_bytes",len(text)),("e_count",e_count
  ),("heptadecary_digit_count",heptadecary_digit_count),(
  "backslase_count",nh),("hexadecary_digit_count",
  hexadecary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iF),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lP),("digit_distribution",n0),("other_body_chars",
  qL),("body_chars",ko),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":iU,"preamble":iU,
  "payload":hr,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nI,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nF,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iU,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nF,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nF,"archive_pad_bytes":nF,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,ko,nF,ko),
  "trailer_hex":(tuple(iO),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iV),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iV),"main_block":len
  (iV),"file_block":len(iV),"archive_block_bytes":len(
  iV)+len(iO),"dir_offset":len(iV),
  "dir_length":nD,"offsets":(len(iV),),"header_bytes":
  iV,"heptadecary_text":text,"escape_chars":i2,
  "heptadecary_data":payload,"heptadecary_encoded":rq}
def bF(ids):
 key=tuple(ids)
 if key in dW:
  return dW[key]
 result=aj(list(ids));dW[key]=result
 return result
def aj(ids):
 freq=iQ(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=cV(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cP(ids)
 cR=float(cP(ids,alphabet_mode="hexaesc")[
  "total"])
 cq=float(cP(ids,alphabet_mode="pentaesc")[
  "total"])
 ct=float(cP(ids,alphabet_mode="tetraesc")[
  "total"])
 dO=float(cP(ids,alphabet_mode="triesc")[
  "total"])
 dB=float(cP(ids,alphabet_mode="duoesc")[
  "total"])
 eR=float(cP(ids,alphabet_mode="unesc")["total"
  ])
 hk=float(cP(ids,alphabet_mode="nonesc")["total"]
  )
 eE=float(cP(ids,alphabet_mode="octesc")[
  "total"])
 dN=float(cP(ids,alphabet_mode="septesc")[
  "total"])
 hw=float(cP(ids,alphabet_mode="senesc")["total"]
  )
 fI=float(ht(ids)["total"])
 cW=float(dL(ids)["total"])
 fQ=float(hE(ids)["total"])
 fh=float(gS(ids)["total"])
 gH=float(im(ids)["total"])
 m5=float(py(ids)["total"]);i8=float(ly(ids)["total"])
 jo=float(lK(ids)["total"])
 jc=float(lF(ids)["total"]);pD=float(rF(ids)["total"])
 mD=float(o9(ids)["total"]);kV=float(m3(ids)["total"])
 lS=float(oa(ids)["total"]);lW=float(oc(ids)["total"])
 lD=float(nL(ids)["total"]);nH=float(qg(ids)["total"])
 qk=float(r9(ids)["total"]);gE=float(ij(ids)["total"])
 oj=float(qV(ids)["total"])
 gz=float(ic(ids)["total"])
 gB=float(ig(ids)["total"])
 gA=float(ie(ids)["total"])
 gD=float(ii(ids)["total"])
 gx=float(ia(ids)["total"])
 gy=float(ib(ids)["total"])
 gC=float(ih(ids)["total"])
 l0=float(oi(ids)["total"]);oh=float(qT(ids)["total"])
 od=float(qQ(ids)["total"]);m7=float(pA(ids)["total"])
 m6=float(pz(ids)["total"]);mZ=float(pw(ids)["total"])
 oe=float(qR(ids)["total"]);nG=float(qf(ids)["total"])
 op=float(qX(ids)["total"]);mg=float(oU(ids)["total"])
 ne=float(pJ(ids)["total"]);mh=float(oV(ids)["total"])
 mp=float(o1(ids)["total"]);nP=float(ql(ids)["total"])
 oT=float(q5(ids)["total"]);km=float(mC(ids)["total"])
 n6=float(qK(ids)["total"])
 hx=float(jm(ids)["total"])
 on=float(qW(ids)["total"]);l3=float(oo(ids)["total"])
 kP=float(m0(ids)["total"]);qU=float(sI(ids)["total"])
 iu=float(j8(ids)["total"]);nt=float(pW(ids)["total"])
 er=float(fd(ids,0.5)[0])if n else 0.0
 i4=float(la(ids)["total"])
 lc=float(nr(ids)["total"]);k8=float(no(ids)["total"])
 nn=float(pS(ids)["total"]);k9=float(np(ids)["total"])
 nq=float(pU(ids)["total"])
 hA=float(jr(ids)["total"])
 nm=float(pP(ids)["total"]);l4=float(oq(ids)["total"])
 gJ=float(it(ids)["total"])
 fi=float(gU(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];ro=kr(ids)
 pm_c=r4(ids);gol=iS(ids);rans_c=nO(ids);tans_c=n5(ids)
 nd,_,_=g5(freq)
 kW=float(sum(f*nd[x]for x,f in freq.items()))
 fN=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 rG=n*h_bits;_,pR=rK(ids);bwt=o0(ids);ppm=qi(ids)
 ctw=pa(ids);rep=eI(ids);dmc=pj(ids)
 ld=float(ns(ids)["total"])
 hm=[("heptadecary",b_lz),("hexadecary",cR),(
  "pentadecary",cq),("tetradecary",ct),(
  "tridecary",dO),("duodecary",dB),("undecary",
  eR),("nonary",hk),("octonary",eE),(
  "septenary",dN),("senary",hw),("quinary",
  fI),("quaternary",cW),("ternary",fQ
  ),("decimal",fh),("binary",gH),("hex",m5),(
  "octal",i8),("shell",jo),("regex",jc),("js",
  pD),("css",mD),("hent",kV),("uesc",lS),(
  "utf7",lW),("puny",lD),("pct",nH),("qp",qk
  ),("base91",gE),("z85",oj),("base45",gz),(
  "base62",gB),("base58",gA),("base85",gD),
  ("base16",gx),("base32",gy),("base64",gC)
  ,("yenc",l0),("xxe",oh),("uue",od),("hqx",
  m7),("hog",m6),("grp",mZ),("wad",oe),("pak"
  ,nG),("zoo",op),("arc",mg),("lha",ne),(
  "arj",mh),("cab",mp),("rar",nP),("ar",oT),(
  "cpio",km),("tar",n6),("7z",hx),("zip",
  on),("zlib",l3),("gzip",kP),("xz",qU),(
  "bzip2",iu),("lzx",nt),("lznt1",i4),("lzrw",
  lc),("lzjb",k8),("lzf",nn),("lzma",k9),(
  "lzo",nq),("snappy",hA),("lz4",nm),("zstd",
  l4),("brotli",gJ),("deflate",fi),("lzss",
  ld),("lzw",float(pV(ids)["total"])),("lz77",ld),(
  "adaptive_huffman",float(fe(ids))),("elias_delta",float(
  ro["totals"]["delta"])),("elias_gamma",float(ro["totals"][
  "gamma"])),("elias_omega",float(ro["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",kW),("shannon_length",fN),("fixed_length",
  float(n*mq(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",rG),("arithmetic_terminated",rG+2 if n
  else 0.0),("adaptive_arithmetic",er),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",pR)]
 ix=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hm)
 elems=core["elements"];counts=core["counts"];nj=counts.get("literal",0)
 rep_n=0;kB=0;su=nj;hd=core["archive_blocks"]
 eP=core["extra_n"];ra=core["chunks"]
 def n2(vals):
  return(r12(rS(vals)),r12(nz(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(r5(vals)))
 def mH(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kg(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];pL=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 rI=sorted(pL,key=lambda r:(-r[1],repr(r[0])))[:10]
 k4=sorted(pL,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mq(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 lM=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "e_chars",split["e_chars"]),("heptadecary_digit_chars",split[
  "heptadecary_digit_chars"]),("backslash_chars",split["backslash_chars"]
  ),("hexadecary_digit_chars",split["hexadecary_digit_chars"]),("x_chars"
  ,split["x_chars"]),("octal_digit_chars",split["octal_digit_chars"]),(
  "hex_digit_chars",split["hex_digit_chars"]),("other_body_chars",split[
  "other_body_chars"]),("line_crlfs",split["line_crlfs"]),("final_crlf",
  split["final_crlf"]),("footer",split["footer"]),("footer_crlf",split[
  "footer_crlf"]),))
 sm=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];iv=[e[6]for e in elems]
 fH=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-rG),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),su,nj,rep_n,kB,ra,
  hd,eP,n,r12(ratio(su,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kB,su)),n2(ml_vals),n2(of_vals)
  ,n2(iv),mH(ml_vals),mH(of_vals),mH
  (core["rep_slots"]),mH([e[2]for e in elems]),lM,(core[
  "wlit"],core["chunk_size"],core["window"]),(ra,hd,
  eP),(su,ra,n),tuple(rI),tuple(k4),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sm,kg((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kg((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",ra,ra),("header_block",hd,ra),(
  "extra_block",eP,ra),("token",su,su),(
  "literal",nj,su),("rep_match",rep_n,su),(
  "explicit_match",kB,su),("match",rep_n+kB,su)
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
 jv=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 ja,prev=[],None
 for k in ks:
  pc=cP(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rl=(0.0,)*6
  else:
   rl=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  ja.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rl);prev=vals
 cn=(fH,ix,jv,tuple(
  ja))
 primary=per_token
 def jw(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cP(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def j9(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 hG=[jw("line_76",line_size=76),jw("line_72",
  line_size=72),jw("no_wrapping",line_size=0),jw(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jw
  ("minimal_heptadecary",alphabet_mode="minimal"),jw(
  "hexadecary_escape",alphabet_mode="hexaesc"),jw(
  "pentadecary_escape",alphabet_mode="pentaesc"),jw(
  "tetradecary_escape",alphabet_mode="tetraesc"),jw(
  "tridecary_escape",alphabet_mode="triesc"),jw(
  "duodecary_escape",alphabet_mode="duoesc"),jw(
  "undecary_escape",alphabet_mode="unesc"),jw("nonary_escape",
  alphabet_mode="nonesc"),jw("octonary_escape",alphabet_mode=
  "octesc"),jw("septenary_escape",alphabet_mode="septesc"),
  jw("senary_escape",alphabet_mode="senesc"),jw(
  "quinary_escape",alphabet_mode="quinesc"),jw(
  "quaternary_escape",alphabet_mode="quatesc"),jw(
  "ternary_escape",alphabet_mode="ternesc"),jw("decimal_escape",
  alphabet_mode="descesc"),jw("decimal_entity",alphabet_mode=
  "dent"),jw("binary_escape",alphabet_mode="binesc"),jw
  ("hex_escape",alphabet_mode="hexesc"),jw("octal_escape",
  alphabet_mode="octalesc"),jw("shell_escape",alphabet_mode=
  "shellesc"),jw("regex_escape",alphabet_mode="regexesc"),
  jw("js_escape",alphabet_mode="jsesc"),jw("css_escape"
  ,alphabet_mode="cssesc"),jw("html_entity",alphabet_mode="hent"
  ),jw("chr_printable",alphabet_mode="chrprint"),jw(
  "checksum_double_sha256",alphabet_mode="check"),jw("lf",
  line_mode="lf"),jw("longer_label",label_mode="longer"),
  jw("no_header_footer",container_mode="no_header_footer"),
  jw("header_footer_excluded",container_mode=
  "header_footer_excluded"),jw("crlfs_excluded",container_mode=
  "crlfs_excluded"),jw("container_excluded",container_mode=
  "data_only"),jw("data_8bit",data_mode="byte8"),jw(
  "data_utf8_newline",data_mode="utf8"),jw("data_dictionary",
  data_mode="dictionary"),jw("reversed",list(reversed(ids))),
  jw("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jw("hapax_removed",[x for x in ids if x not in hapax]),
  jw("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  hG.append(jw(f"cap_{cap_k}_overflow",j9(
   cap_k)))
 half=n//2
 rZ=[jw("first_half",ids[:half]),jw("second_half",
  ids[half:]),jw("even_positions",ids[1::2]),jw(
  "odd_positions",ids[0::2])]
 if hapax:
  mK=gi(hapax)[0];pk=[x for x in ids if x!=mK]
 else:
  pk=list(ids)
 rn=[]
 for x in ids:
  rn.append(x)
  if x in hapax:
   rn.append(x)
 jk=[jw("drop_one_hapax_type",pk),jw(
  "duplicate_hapax",rn)]
 variants=(tuple(hG),tuple(rZ),tuple(jk))
 sgt=so(freq)if n else{"h":0.0,"p0":0.0}
 qD=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=lH(freq)[0];katz_h=g6(freq)[0];jm_h=kx(jm_qs(freqs))
 kn_h,mkn_h,_=k1(freq);wb_h,og,_=lY(freq)
 rt,qv,sd_b=dw(ids);huff_l=ratio(kW,n)
 nX=ratio(fN,n);rw=float(mq(v))if v>1 else 0.0
 h5=(fd(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(pR,n)
 lz_c=len(k7(ids)["phrases"]);rM=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 r6=ratio(sum(ppm["escape_counts"].values()),n)
 rt=[("heptadecary",ratio(b_lz,n)*ln2),("hexadecary",ratio(
  cR,n)*ln2),("pentadecary",ratio(cq,n)*ln2)
  ,("tetradecary",ratio(ct,n)*ln2),("tridecary",ratio(
  dO,n)*ln2),("duodecary",ratio(dB,n)*ln2),(
  "undecary",ratio(eR,n)*ln2),("nonary",ratio(hk,n)
  *ln2),("octonary",ratio(eE,n)*ln2),("septenary",ratio(
  dN,n)*ln2),("senary",ratio(hw,n)*ln2),("quinary"
  ,ratio(fI,n)*ln2),("quaternary",ratio(cW,n)*
  ln2),("ternary",ratio(fQ,n)*ln2),("decimal",ratio(
  fh,n)*ln2),("binary",ratio(gH,n)*ln2),("hex",ratio
  (m5,n)*ln2),("octal",ratio(i8,n)*ln2),("shell",ratio(
  jo,n)*ln2),("regex",ratio(jc,n)*ln2),("js",ratio(
  pD,n)*ln2),("css",ratio(mD,n)*ln2),("hent",ratio(
  kV,n)*ln2),("uesc",ratio(lS,n)*ln2),("utf7",ratio(
  lW,n)*ln2),("puny",ratio(lD,n)*ln2),("pct",ratio(
  nH,n)*ln2),("qp",ratio(qk,n)*ln2),("base91",ratio(
  gE,n)*ln2),("z85",ratio(oj,n)*ln2),("base45",ratio(
  gz,n)*ln2),("base62",ratio(gB,n)*ln2),("base58",
  ratio(gA,n)*ln2),("base85",ratio(gD,n)*ln2),(
  "base16",ratio(gx,n)*ln2),("base32",ratio(gy,n)*ln2
  ),("base64",ratio(gC,n)*ln2),("yenc",ratio(l0,n)*ln2)
  ,("xxe",ratio(oh,n)*ln2),("uue",ratio(od,n)*ln2),("hqx",
  ratio(m7,n)*ln2),("hog",ratio(m6,n)*ln2),("grp",ratio(
  mZ,n)*ln2),("wad",ratio(oe,n)*ln2),("pak",ratio(nG
  ,n)*ln2),("zoo",ratio(op,n)*ln2),("arc",ratio(mg,n)*ln2),
  ("lha",ratio(ne,n)*ln2),("arj",ratio(mh,n)*ln2),("cab",
  ratio(mp,n)*ln2),("rar",ratio(nP,n)*ln2),("ar",ratio(
  oT,n)*ln2),("cpio",ratio(km,n)*ln2),("tar",ratio(
  n6,n)*ln2),("7z",ratio(hx,n)*ln2),("zip",ratio(
  on,n)*ln2),("zlib",ratio(l3,n)*ln2),("gzip",ratio(
  kP,n)*ln2),("xz",ratio(qU,n)*ln2),("bzip2",ratio(
  iu,n)*ln2),("lzx",ratio(nt,n)*ln2),("lznt1",ratio(
  i4,n)*ln2),("lzrw",ratio(lc,n)*ln2),("lzjb",ratio(
  k8,n)*ln2),("lzf",ratio(nn,n)*ln2),("lzma",ratio(
  k9,n)*ln2),("lzo",ratio(nq,n)*ln2),("snappy",ratio(
  hA,n)*ln2),("lz4",ratio(nm,n)*ln2),("zstd",ratio(
  l4,n)*ln2),("brotli",ratio(gJ,n)*ln2),("deflate",
  ratio(fi,n)*ln2),("lzss",ratio(ld,n)*ln2),("lzw",
  ratio(pV(ids)["total"],n)*ln2),("lz77",ratio(ld,n)*ln2),(
  "adaptive_huffman",ratio(fe(ids),n)*ln2),("elias_delta",
  ratio(ro["totals"]["delta"],n)*ln2),("elias_gamma",ratio(ro[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(ro["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",r6),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",rM),(
  "huffman",huff_l*ln2),("shannon_length",nX*ln2),("fixed_length",
  rw*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(rG+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  h5*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qD),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  og),("perks",gV(freqs,ratio(1,v))[0]),("laplace",
  gV(freqs,1.0)[0]),("jeffreys",gV(freqs,0.5)[0]),(
  "wolpert_wolf",gV(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",rX(freqs)["primary"])]+rt
 lE={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sn=sd_b/ln2;entropy_comp=[]
 for label,val in rt:
  val_b=val if label in lE else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sn)),r12(ratio(val_b-per_token,sn))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qv]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pb=mE=ri=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pb+=ratio(count,v)
  mE+=ratio(k*count,n)
  mX=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);ri+=mX
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  pQ=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=pQ
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pb),r12(mE),r12(mX),r12(ri),r12(pQ),r12
   (cum_lz),r12(rS([occ_lengths[i]for i in idx])),r12(rS([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  ri+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(rS([occ_lengths[i
  ]for i in gt_idx])),r12(rS([first_pos[x]for x in gt]))))
 mB=(h_bits,per_token)
 gW=gi(x for x,f in freq.items()if f>=3);per_id=[]
 sc,sb={},{}
 for ident in gW:
  f=freq[ident];p=ratio(f,n);nV= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;r0=list(ids);r0.remove(ident)
  qO=[x for x in ids if x!=ident]
  def leave(seq):
   qB=iQ(seq)
   hb=(cV(qB)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cP(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mB):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,p9=leave(r0);typ,qN=leave(qO)
  sc[ident]=qN[1]-mB[1];sb[ident]=p9[1]-mB[1]
  j3=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(nV),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(j3),r12(ratio(j3,b_lz)))+occ+typ)
 if gW:
  mk=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  q6=[gi(x for x in gW if test(sc[x]))for
   test in mk]
  mN=sorted(gW,key=lambda x:(-freq[x],repr(x)))
  pl=sorted(gW,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sc[x]),r12(sb[x])
    )
  eligible=(len(gW),stats4([sc[x]for x in gW]),
   stats4([sb[x]for x in gW]),[(len(bd),bd)for bd in
   q6],[entry(x)for x in mN[:10]],[entry(x)for x in pl[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nz(vals)),r12(r5(vals))]
  bands={"above_mean":gi(x for x,f in freq.items()if f*v>n),
   "at_mean":gi(x for x,f in freq.items()if f*v==n),
   "below_mean":gi(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"heptadecary":cn,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def lR(ids):
 freq=iQ(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def mI():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def iB():
 out=[]
 for text in mI():
  out+=re.findall(r"analyze_results identifier-heptadecary-escape",text,
   flags=re.IGNORECASE)
 return out
def dA():
 return sum(len(re.findall(r"identifier-heptadecary-escape",t,flags=re.
  IGNORECASE))for t in mI())
def test_analyze_results_identifier_heptadecary_escape_total():
 ids=co();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_heptadecary_escape_maximum():
 ids=co()
 assert max(iQ(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gw(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_heptadecary_escape_minimum():
 ids=co()
 assert min(iQ(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gw(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_heptadecary_escape_plugin():
 r8=bF(co())
 assert r8["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_heptadecary_escape_primary():
 r8=bF(co())
 assert r8["heptadecary"]==EXPECTED_HEPTADECARY
 assert r8["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HEPTADECARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","e_chars",
  "heptadecary_digit_chars","backslash_chars","hexadecary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==17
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HEPTADECARY[1])==96
 assert EXPECTED_HEPTADECARY[1][0][0]=="heptadecary"
 assert EXPECTED_HEPTADECARY[1][1][0]=="hexadecary"
 assert EXPECTED_HEPTADECARY[1][2][0]=="pentadecary"
 assert EXPECTED_HEPTADECARY[1][3][0]=="tetradecary"
 assert EXPECTED_HEPTADECARY[1][4][0]=="tridecary"
 assert EXPECTED_HEPTADECARY[1][5][0]=="duodecary"
 assert EXPECTED_HEPTADECARY[1][6][0]=="undecary"
 assert EXPECTED_HEPTADECARY[1][7][0]=="nonary"
 assert EXPECTED_HEPTADECARY[1][8][0]=="octonary"
 assert EXPECTED_HEPTADECARY[1][9][0]=="septenary"
 assert EXPECTED_HEPTADECARY[1][10][0]=="senary"
 assert EXPECTED_HEPTADECARY[1][11][0]=="quinary"
 assert EXPECTED_HEPTADECARY[1][12][0]=="quaternary"
 assert EXPECTED_HEPTADECARY[1][13][0]=="ternary"
 assert EXPECTED_HEPTADECARY[1][14][0]=="decimal"
 assert EXPECTED_HEPTADECARY[1][15][0]=="binary"
 assert EXPECTED_HEPTADECARY[1][16][0]=="hex"
 assert EXPECTED_HEPTADECARY[1][17][0]=="octal"
 assert EXPECTED_HEPTADECARY[1][18][0]=="shell"
 assert EXPECTED_HEPTADECARY[1][19][0]=="regex"
 assert EXPECTED_HEPTADECARY[1][20][0]=="js"
 assert EXPECTED_HEPTADECARY[1][21][0]=="css"
 assert EXPECTED_HEPTADECARY[1][22][0]=="hent"
 assert EXPECTED_HEPTADECARY[1][23][0]=="uesc"
 assert EXPECTED_HEPTADECARY[1][24][0]=="utf7"
 assert EXPECTED_HEPTADECARY[1][25][0]=="puny"
 assert EXPECTED_HEPTADECARY[1][26][0]=="pct"
 assert EXPECTED_HEPTADECARY[1][27][0]=="qp"
 assert EXPECTED_HEPTADECARY[1][28][0]=="base91"
 assert EXPECTED_HEPTADECARY[1][29][0]=="z85"
 assert EXPECTED_HEPTADECARY[1][30][0]=="base45"
 assert EXPECTED_HEPTADECARY[1][31][0]=="base62"
 assert EXPECTED_HEPTADECARY[1][32][0]=="base58"
 assert EXPECTED_HEPTADECARY[1][33][0]=="base85"
 assert EXPECTED_HEPTADECARY[1][34][0]=="base16"
 assert EXPECTED_HEPTADECARY[1][35][0]=="base32"
 assert EXPECTED_HEPTADECARY[1][36][0]=="base64"
 assert EXPECTED_HEPTADECARY[1][37][0]=="yenc"
 assert EXPECTED_HEPTADECARY[1][38][0]=="xxe"
 assert EXPECTED_HEPTADECARY[1][39][0]=="uue"
 assert EXPECTED_HEPTADECARY[1][40][0]=="hqx"
 assert EXPECTED_HEPTADECARY[1][41][0]=="hog"
 assert EXPECTED_HEPTADECARY[1][42][0]=="grp"
 assert EXPECTED_HEPTADECARY[1][43][0]=="wad"
 assert EXPECTED_HEPTADECARY[1][44][0]=="pak"
 assert EXPECTED_HEPTADECARY[1][45][0]=="zoo"
 assert EXPECTED_HEPTADECARY[1][46][0]=="arc"
 assert EXPECTED_HEPTADECARY[1][47][0]=="lha"
 assert EXPECTED_HEPTADECARY[1][48][0]=="arj"
 assert EXPECTED_HEPTADECARY[1][49][0]=="cab"
 assert EXPECTED_HEPTADECARY[1][50][0]=="rar"
 assert EXPECTED_HEPTADECARY[1][51][0]=="ar"
 assert EXPECTED_HEPTADECARY[1][52][0]=="cpio"
 assert EXPECTED_HEPTADECARY[1][53][0]=="tar"
 assert EXPECTED_HEPTADECARY[1][54][0]=="7z"
 assert EXPECTED_HEPTADECARY[1][55][0]=="zip"
 assert EXPECTED_HEPTADECARY[1][56][0]=="zlib"
 assert EXPECTED_HEPTADECARY[1][57][0]=="gzip";assert prim[42][22][7][0]=="e_count"
 assert prim[42][22][8][0]=="heptadecary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="hexadecary_digit_count"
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
 assert EXPECTED_HEPTADECARY[1][58][0]=="xz"
 for row in EXPECTED_HEPTADECARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HEPTADECARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_heptadecary_escape_prefix():
 rows=EXPECTED_HEPTADECARY[3];prim=EXPECTED_HEPTADECARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_heptadecary_escape_variants():
 r8=bF(co())
 assert r8["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==46
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_heptadecary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_heptadecary_escape_comp():
 r8=bF(co())
 assert r8["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==129
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["heptadecary",
  "hexadecary","pentadecary","tetradecary","tridecary","duodecary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert r8["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert r8["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_heptadecary_escape_spectrum():
 r8=bF(co())
 assert r8["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_heptadecary_escape_eligible():
 r8=bF(co())
 assert r8["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_heptadecary_escape_elig_ids():
 oX=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);oX+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(oX)==EXPECTED_ELIGIBLE[0]
 assert len(set(oX))==len(oX);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(oX);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_heptadecary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 oZ=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert oZ==sorted(oZ)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_heptadecary_escape_summary():
 r8=bF(co())
 assert r8["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_heptadecary_escape_bands():
 r8=bF(co())
 assert r8["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_heptadecary_escape_top_shares():
 ids=co();assert lR(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_heptadecary_escape_top10():
 freq=iQ(co())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_heptadecary_escape_bottom10():
 freq=iQ(co())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_heptadecary_escape_dist():
 freq=iQ(co())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_heptadecary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rm(1)+gamma)<1e-9
 assert abs(qM(1)-math.pi**2/6)<1e-9;assert eB(5)=="00101"
 assert ex(5)=="01101";assert eF(4)=="101000"
 assert bK(1)==[0];assert bK(2)==[1]
 assert bK(3)==[0,0];assert bK(4)==[1,0]
 assert dt(0)==8
 assert bt(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,
  0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bt(b"\x00","primary",64,b"\r\n")[0]==b"\\e00"
 assert bt(b"Hello","primary",64,b"\r\n")[0]==b"\\e44\\e5G\\e66"b"\\e66\\e69"
 assert bt(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bt(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\e0\\e1\\eA\\eF0"
 assert bt(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert aM(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert aM(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bt(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert aM(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aM(b"\\p121\r\n","pentaesc",64,b"\r\n",[5])is None
 assert bt(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert aM(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aM(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert bt(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aM(b"\\t000\\t168\r\n","triesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aM(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bt(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bt(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bt(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bt(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bt(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bt(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bt(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\e57\\e00"
 assert aM(b"\\e00\r\n","primary",64,b"\r\n",[4])==b"\x00"
 assert aM(b"\\e44\\e5G\r\n","primary",64,b"\r\n",[
  8])==b"He"
 assert aM(b"\\eF0\r\n","primary",64,b"\r\n",[4])==b"\xff"
 assert aM(b"\\e0a\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\e0b\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\e0c\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\e0d\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\e0e\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\e0f\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\eF1\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\eGG\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\e0H\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert aM(b"e00\r\n","primary",64,b"\r\n",[3])is None
 assert aM(b"\\e0\r\n","primary",64,b"\r\n",[3])is None
 assert aM(b"\\e0\\e1\\eA\\eF0\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert aM(b"\\e00\r\n","minimal",64,b"\r\n",[4])is None
 assert aM(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aM(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert aM(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aM(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aM(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aM(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aM(b"\\8000\\8377\r\n","octesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aM(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aM(b"\\7000\\7513\r\n","septesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aM(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aM(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aM(b"\\t100111\r\n","ternesc",64,b"\r\n",[8
  ])is None
 assert bt(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aM(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bt(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aM(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aM(b"Hi&<>$'\\e57\\e00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert aM(b"\\e00 \r\n","primary",64,b"\r\n",[5])is None
 assert aM(b"\\e00\t\r\n","primary",64,b"\r\n",[5])is None
 assert aM(b"\xff\\e00\r\n","primary",64,b"\r\n",[5
  ])is None
 mr=bt(b"foob","check",64,b"\r\n")
 qm=aM(mr[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in mr[3]])
 assert qm[:4]==b"foob";assert len(qm)==8
 single=cP(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["heptadecary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["heptadecary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("e_count",single["data_bytes"])
 assert single["fields"][8]==("heptadecary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("hexadecary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cP(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cP(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 pN=cP([f"x{i}"for i in range(70)]);assert pN["chunks"]==1
 assert pN["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"hexaesc"},{"alphabet_mode":"pentaesc"},{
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
  assert cP(seq,**kw)["decode_ok"]is True,kw
 assert ht(seq)["decode_ok"]is True
 assert dL(seq)["decode_ok"]is True
 assert hE(seq)["decode_ok"]is True
 assert lK(seq)["decode_ok"]is True
 assert lF(seq)["decode_ok"]is True;assert rF(seq)["decode_ok"]is True
 assert o9(seq)["decode_ok"]is True;assert m3(seq)["decode_ok"]is True
 assert nL(seq)["decode_ok"]is True;assert qg(seq)["decode_ok"]is True
 assert ij(seq)["decode_ok"]is True;assert qV(seq)["decode_ok"]is True
 assert ic(seq)["decode_ok"]is True
 assert ic(seq)["decode_ok"]is True
 assert ig(seq)["decode_ok"]is True;assert qR(seq)["decode_ok"]is True
 assert qf(seq)["decode_ok"]is True;assert oU(seq)["decode_ok"]is True
 assert oV(seq)["decode_ok"]is True;assert o1(seq)["decode_ok"]is True
 assert ql(seq)["decode_ok"]is True;assert q5(seq)["decode_ok"]is True
 assert mC(seq)["decode_ok"]is True
 assert jm(seq)["decode_ok"]is True;assert qW(seq)["decode_ok"]is True
 assert oo(seq)["decode_ok"]is True;assert m0(seq)["decode_ok"]is True
 assert sI(seq)["decode_ok"]is True;assert j8(seq)["decode_ok"]is True
 assert pW(seq)["decode_ok"]is True;assert la(seq)["decode_ok"]is True
 assert no(seq)["decode_ok"]is True;assert pS(seq)["decode_ok"]is True
 assert np(seq)["decode_ok"]is True;assert pU(seq)["decode_ok"]is True
 assert jr(seq)["decode_ok"]is True;assert pP(seq)["decode_ok"]is True
 assert oq(seq)["decode_ok"]is True
 assert it(seq)["decode_ok"]is True
 assert gU(seq)["decode_ok"]is True
 assert ns(seq)["decode_ok"]is True;assert q4(seq)["decode_ok"]is True
 assert fe(seq)==q4(seq)["total"];empty=bF([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["heptadecary"][3]==()
 qp=bF(["a"]*20);assert qp["eligible"][0]==1
 assert qp["plugin"][0]==0.0;assert qp["primary"]>0.0
 nA=["a","b","a","c","a","b"];mixed=bF(nA)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert r4(seq)["decode_ok"]is True
 assert iS(seq)["decode_ok"]is True
 assert n5(seq)["decode_ok"]is True;assert nO(seq)["decode_ok"]is True
 assert kr(seq)["decode_ok"]is True;assert pV(seq)["decode_ok"]is True
def test_analyze_results_identifier_heptadecary_escape_first_last():
 ids=co();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert iB()==EXPECTED_DOC_ANCHORS
 assert dA()==EXPECTED_DOC_OCCURRENCES
