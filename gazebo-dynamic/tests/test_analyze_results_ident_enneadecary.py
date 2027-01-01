"""Static parity contract (#9104): scripts/analyze_results.py identifier-enneadecary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_enneadecary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_enneadecary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_ENNEADECARY,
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
def cv():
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
def iY(ids):
 return Counter(ids)
def gE(ids,target):
 return sorted(x for x,f in iY(ids).items()if f==target)
def nH(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def r1(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sf(vals):
 if not vals:
  return 0.0
 mu=r1(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(r1(vals)),r12(nH(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def c6(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rv(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def qU(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def r7(freqs,n=None,v=None,js=None,ns=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if ns is None:
  ns=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,ns):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rv(big_a+1)-sum(((f+a)/big_a)*rv(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);rX=rows[0]if rows else None
 for r in rows:
  if rX is None or r["w"]>rX["w"]:
   rX=r
 return{"rows":rows,"primary":primary,"map":rX,"n":n,"v":v}
hQ=0.5772156649015328606
def cV(k):
 pF=sum(1/j for j in range(1,k));psi_k= -hQ+pF
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 pK=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*pK
def cY(freq):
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
def dD(ids):
 freq=iY(ids);n,v=len(ids),len(freq)
 kE=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jn=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kE],[(label,0.0)for label in
   jn],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=c6(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sc=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+cV(f))for f in freq.
  values())
 pg=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pg*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  pW=0.0
  for ident,f in freq.items():
   sn=dict(freq);sn[ident]-=1;pW+=(f/n)*c6(sn)
  nj=n*h-(n-1)*pW
 else:
  nj=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 rD=[("miller_madow",h+corr),("panzeri_treves",sc),(
  "grassberger",grassberger),("hausser_strimmer",cY(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nj)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sv=sum(1 for f in freq.values()if f>10)
 rr=sum(1 for f in freq.values()if 2<=f<=10)
 ki=(sv+rr/theta if theta>0 else float(v))
 if pg>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pg*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pg+v1/pg*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 i1=(v/pg if pg>0 else float(v))
 qE=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",ki),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  i1),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return rD,qE,sd_b
def g3(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rv(big_a+1)-sum(((f+beta)/big_a)*rv(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def f4(freqs,so):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or so>=1:
  return 0.0
 return-sum((1-so)*(f/n)*math.log((1-so)*(f/n))for f in freqs)
def sP(freqs,so,split):
 base=f4(freqs,so)
 if so>0 and split>0:
  return base+so*math.log(split/so)
 return base
def l8(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);so=v1/(n+v1)if n+v1>0 else 0.0
 return(f4(freqs,so),sP(freqs,so,v1),so)
def kF(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def iI(ps,qs):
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
def kn_qs(freqs,pp=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pp*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pp,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fM(freq):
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
 _,_,_,_,c1,c2,c3=fM(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def k9(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kF(qs),kF(qms),lam
def hg(freq):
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
def k8(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kF(jm_qs(freqs)),hg(freq))
def pM(freq,og=5,pp=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>og for f in freqs];rt=n if n_q is None else n_q
 qs=[(f-pp)/rt if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);so=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sB=sum(u for u,s in zip(lower,seen)if not s)
  alpha=so/sB if sB else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kF(qs),"alpha":alpha,"r":so,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hf(freq):
 raw=pM(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,og=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>og for f in freqs];rt=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rt if s and rt else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kF(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def lP(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def eT(freq,kmax=10,q0=False,use_z=True,jz=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qg=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qg):
  q=qg[idx-1]if idx else 0;t=(qg[idx+1]if idx+1<len(qg)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qg if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jz is not None:
  b=jz;a=r1([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if q0 else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=r1(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def n4(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sz(freq,kmax=10,q0=False,use_z=True,jz=None,
 so=None,pp="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=eT(freq,kmax=kmax,q0=
  q0,use_z=use_z,jz=jz)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if so is None else so
 def pC(k):
  if pp=="none":
   return float(k)
  if pp=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return n4(k,b)
 fstars=[pC(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kF(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jw(freq):
 raw=sz(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def cZ(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def he(sQ):
 items=sorted(sQ.items())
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
def bG(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hG(freq):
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
def dP(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=he(freq);h_bits=c6(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fm(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mB(x):
 return math.ceil(math.log2(x))if x>1 else 0
def li(seq):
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
def rT(seq,l7=None):
 parse=li(seq);v=(len(set(seq))if l7 is None else l7)
 literal=mB(max(v,1))
 bits=sum(mB(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mB(max(parse["dict_size"],1))
 return parse,float(bits)
def rU(seq):
 n=len(seq);freq=iY(seq)
 h_bits=(c6(freq)/math.log(2)if n else 0.0);parse,bits=rT(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def lV(x):
 return(1,x)if isinstance(x,str)else(0,x)
def ju(seq):
 sent="__sentinel__";sh=set(seq)
 while sent in sh:
  sent+="_"
 return sent
def hL(ranks):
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
def bX(ranks):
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
def lD(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def su(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bI(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def o8(seq,fU="first",qa=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=lV)
 if fU=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=bX([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=ju(seq);ext=seq+[sent]
  if fU=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hL([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=su(last)
 if qa is not None:
  hs=list(qa)
 elif sent is not None:
  hs=[sent]+alphabet
 else:
  hs=alphabet
 mtf=lD(last,hs)
 h_mtf_bits=bI(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bI(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 mH=[];idx=primary_index
 for _ in range(m):
  mH.append(last[idx]);idx=lf[idx]
 sm=mH[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sm==ext,}
def qr(seq,nG=2,method="C",l4=True,p8=None):
 seq=list(seq);n=len(seq);sL=len(set(seq))
 sM=(sL if p8 is None else p8)
 contexts={o:{}for o in range(nG+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jh=None
  for order in range(nG,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();ro=contexts[order].get(ctx)
   if not ro:
    escape_counts[order]+=1
    continue
   total=sum(ro.values());distinct=len(ro);c=ro.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jh=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jh is None:
   jh= -1;prob*=(1/sM if sM>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jh)
  if l4 or jh<0:
   top=nG
  else:
   top=jh
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   ro=contexts[order].setdefault(ctx,Counter());ro[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nt(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pl(seq,nF=2,alpha=0.5,prior=0.5,kc=None):
 seq=list(seq);n=len(seq);sL=len(set(seq))
 sK=(sL if kc is None else kc);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def r6(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nF,t)+1)]
  for ctx in path:
   r6(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*sK)if sK>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jo=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if sK>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*sK))
  mE=None;mD=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nF:
    new_pw=node["log_pe"]
   else:
    if mE is not None:
     node["sum_child"]+=(mD-mE)
    new_pw=nt(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mE,mD=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jo;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qd(node,depth,nF=2,prior=0.5):
 if depth==nF:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jl(seq,tie="min_repr",ku="overlap",og=2,cap=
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
  if ku=="nonoverlap":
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
  if best<og:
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
def fv(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fv(a,rules)+fv(b,rules)
def eQ(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jl(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mB(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pr(seq,alpha0=0.5,og=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def nK(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[nK(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  bY=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=og and(not guard or bY>st["tc"][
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
def nU(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gq(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def oK(freq,m,alloc="primary"):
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
def nW(seq,m=None,alloc="primary",eA="asc",rH=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=iY(seq);n,v=len(seq),len(freq)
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
  alphabet=gq(freq)
 q=oK(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nM=(list(range(n))if rH else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nM:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rx=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rx+math.log2(x_final)
 else:
  total_bits=float(8*(rx+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qN=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qN[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qN[slot]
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
 py=list(reversed(seq))if rH else list(seq)
 decode_ok=bool(ok and decoded==py)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rx,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rx-len
  (stack),"decoded":decoded}
def gr(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def od(seq,table_l=None,alloc="primary",eA="asc",
 rH=False,end_state=None,hJ=None,spread=2654435761):
 seq=list(seq);freq=iY(seq);n,v=len(seq),len(freq)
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
  alphabet=gq(freq)
 q=oK(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gr(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nM=(list(range(n))if rH else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nM:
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
 initial=cur;rx=sum(nb_by_pos)
 if hJ is None:
  hJ=r_bits
 total_bits=float(hJ+rx)if n else 0.0;stack=list(emitted)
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
 py=list(reversed(seq))if rH else list(seq)
 decode_ok=bool(ok and decoded==py and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rx,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rx if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fE(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fD(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fE(m)
 return q+1+(b-1 if rem<cutoff else b)
def dN(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fE(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def fR(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gq(freq)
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
def i0(ids,nV="freq_desc",rG=None,unary="zeros_one"):
 ids=list(ids);freq=iY(ids);order=fR(ids,freq,nV)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rG is not None:
  m_star=rG
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fD(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fD(r,m_star)for r in occ_ranks]
 codewords={x:dN(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fE(m_star);ok=True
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
def dK(v):
 return 2*(v.bit_length()-1)+1
def dJ(v):
 fl=v.bit_length()-1
 return dK(fl+1)+fl
def dL(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fz(v):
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
def bZ(v):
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
hP=(("delta",eF,dJ),("gamma",
 eJ,dK),("omega",eN,dL)
 ,("fibonacci",bZ,fz),("unary",eW,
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
dX={"delta":e6,"gamma":e7,"omega":
 e8}
def kC(ids,nV="freq_desc",offset=0):
 ids=list(ids);freq=iY(ids);order=fR(ids,freq,nV)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in hP:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=dX[label](bits,pos)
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
def lK(freq,limit=10,nk=False,qQ=False,
 eK=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mB(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gq(freq);rank={x:i for i,x in enumerate(asc)}
 def sC(x):
  return-rank[x]if qQ else rank[x]
 sD=[(freq[x],0,sC(x),x)for x in asc]
 sD.sort(key=lambda t:(t[0],t[1],t[2]))
 if eK:
  queue=sorted(sD,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sD)
 for _level in range(used,1,-1):
  ql=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];ql.append((a[0]+b[0],1,len(ql),(a,b)))
  merged=sD+ql
  merged.sort(key=lambda t:(t[0],-t[1]if nk else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def se(ids,limit=10,**kw):
 ids=list(ids);freq=iY(ids)
 lengths,feasible,used=lK(freq,limit,**kw);codewords={}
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
oA="\uffffNYT"
def oJ(counts,distinct,lF,i5,fH):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fH is not None:
   weight=counts.get(x,0)+(fH or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if i5:
  heap.append((lF,0,oA,len(distinct),("leaf",oA)))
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
def jQ(seq,bitstring,distinct,width,k6,lF,
 lO,fH):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rM=(lO or fH is not None or len(counts)<v)
  root,_paths,ra=oJ(counts,distinct,lF,rM,
   fH)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==oA:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(k6):
    return False,pos,len(bitstring)-pos
   symbol=k6[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rc(seq,lF=1.0,lO=False,i6="id_asc",
 jF=False,f3=False,fH=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jF:
  width=mB(v+1)
 else:
  width=mB(v)
 if i6=="first":
  k6=[]
  for x in seq:
   if x not in k6:
    k6.append(x)
 else:
  k6=list(distinct)
 pJ={x:i for i,x in enumerate(k6)};counts={};rows=[];mv=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jp=x in counts;gY=counts.get(x,0)
  if f3:
   counts[x]=gY+1
  rM=(lO or fH is not None or len(counts)<v)
  _root,paths,ra=oJ(counts,distinct,lF,rM,
   fH)
  if jp:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fH is not None or jp or f3:
   code=paths[x]
   if jp:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qf=paths[oA];fixed=format(pJ[x],"b").zfill(width)if width else""
   code=qf+fixed;split[0]+=len(qf);split[1]+=width
  if not jp:
   first_bits[x]=len(code)
  cum+=len(code);mv.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jp,gY,code,len(code),cum))
  if not f3:
   counts[x]=gY+1
 bitstring="".join(mv)
 fG=(lO or fH is not None or len(counts)<v)
 _root,final_paths,final_depths=oJ(counts,distinct,lF,
  fG,fH)
 if f3:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=jQ(seq,bitstring,distinct,width,
   k6,lF,lO,fH)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fn(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mB(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;rK=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,oA,v,nyt))
  rK(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pd=c1 or c2
   if pd:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pd))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def j2(seq,i,window,max_len,overlap,jC):
 n=len(seq);o6,best_d=0,0;rZ=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=rZ if overlap else min(rZ,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>o6 or(jC and ell==o6 and ell>0):
   o6,best_d=ell,d
   if o6==rZ and not jC:
    break
 return o6,best_d
def nB(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jC=False,hh=True,lA=True,fK=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mB(v)if v>1 else 0;le=(1 if hh else 0)+width
 mN=mB(window)if window>1 else 0
 pO=mB(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,q9=j2(seq,i+1,window,max_len,overlap,jC
    )
   if pv>=ell+1:
    g5=True
  if g5:
   charge=le;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lA else 0)+mN+pO);cum+=charge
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
def gk(seq,order):
 freq=iY(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gq(freq)
def lt(codes,initial,offset=0,cap=None,pa=None,lB=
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
  out.extend(cur);skip=(lB is not None and len(prev)>=lB)
  if not skip:
   if cap is not None and pa=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pa=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def p4(seq,order="sorted",offset=0,cap=None,pa=None,
 lB=None,l9="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gk(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lB is not None and len(w)>=lB:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pa=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pa=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rb,r5 in raw:
  if l9=="fixed_final":
   width=mB(max(2,final_size))
  elif l9=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mB(vv))
  elif l9=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mB(r5+1))
  else:
   width=max(1,mB(r5))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,r5),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,r5))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lt([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pa=pa,lB=lB)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bz(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);l5=limit if feasible else mB(m)
 order={x:i for i,x in enumerate(alphabet)}
 sD=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sD)
 for _level in range(l5,1,-1):
  ql=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];ql.append((a[0]+b[0],1,len(ql),(a,b)))
  queue=sorted(sD+ql,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def jT(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def g2(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jC=False,header_mode="primary",iL=4,p6=15,
 pB=False,kT=False,pb=False,hk=False,
 cr=None):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hk:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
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
 if pb:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bz(freq,alphabet,p6)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=jT(lengths,alphabet)
  pU={x:codes[x]for x in ll_alphabet if x in codes}
  kB={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pB:
   w_ll=mB(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bz(ll_freq,ll_alphabet,p6)
  if kT:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bz(dist_freq,dist_alphabet,p6)
  pU=jT(ll_lengths,ll_alphabet)
  kB=jT(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pb:
  header=3+iL*len(alphabet)
 else:
  lg=(len(ll_alphabet)if cr is None else
   cr)
  header=(3+iL*lg+iL*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kd=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kd.append(pU[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kd.append(pU[("len",ell)])
   kd.append(kB[arg])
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
 kd.append(pU[("eob",)]);bits="".join(kd)
 rev_ll={c:x for x,c in pU.items()}
 qC={c:x for x,c in kB.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qC),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qC:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qC[hit_d]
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
def de(seq,pos,fA,mode):
 if mode=="single":
  return 0
 if fA:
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
  if fA:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bN(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def iB(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jC=False,gX="primary",n0=4,iL=4
 ,header_mode="primary",p6=15,hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hk:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 gW=[];sd=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sd.append((start,arg))
  else:
   n7=sd[0][0]if sd else start
   gW.append((n7,list(sd),ell,arg));sd=[]
 if sd:
  gW.append((sd[0][0],list(sd),0,0))
 n_ctx=bN(gX);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fA=True
 for _start,lits,_ell,_d in gW:
  for pos1,sym in lits:
   ctx=de(seq,pos1-1,fA,gX);fA=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bz(lit_freq[c],distinct,64 if p6 is
  None else p6)for c in range(n_ctx)]
 no=[jT(lit_lengths[c],distinct)for c in range(n_ctx)]
 mG=sorted({(len(lits),ell)for _s,lits,ell,_d in gW})
 cmd_alphabet=mG+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in gW:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bz(cmd_freq,cmd_alphabet,64 if p6 is
  None else p6)
 mF=jT(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(n0)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*n0;explicit=0;gU=[]
 for _s,_lits,ell,d in gW:
  if not ell:
   gU.append(None)
   continue
  if n0 and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;gU.append(sym)
  if n0:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:n0]
 dist_lengths=bz(dist_freq,dist_alphabet,64 if p6
  is None else p6)
 kB=jT(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+iL*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kd=[]
 for idx,(start,lits,ell,d)in enumerate(gW,1):
  pair=(len(lits),ell);rm=cmd_lengths[pair];kd.append(mF[pair])
  pS=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   pS.append(ln);kd.append(no[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pq=0
  if ell:
   sym_d=gU[idx-1];pq=dist_lengths[sym_d]
   kd.append(kB[sym_d]);kt=start+len(lits)
   for j in range(ell):
    allocated[kt-1+j]+=(rm+pq)/ell
    covered_counts[seq[kt-1+j]]+=1
  charge=rm+sum(pS)+pq;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rm,
   pq,tuple(pS),sum(pS),charge,payload))
  gZ=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);gZ+=seq[cs-1:cs-1+ell]
  for x in set(gZ):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kd.append(mF[("eob",)]);bits="".join(kd)
 sp={c:x for x,c in mF.items()}
 sq=[{c:x for x,c in codes.items()}for codes in no]
 qC={c:x for x,c in kB.items()}
 rY=max((len(c)for c in sp),default=0)
 r0=[max((len(c)for c in rev),default=0)for rev in sq]
 p7=max((len(c)for c in qC),default=0)
 def qx(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;po=[];ck=True
 while True:
  sym,pos2=qx(sp,pos,rY)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if gX=="single":
    ctx=0
   elif ck:
    base=0;ctx=(2*base+(len(decoded)%2)if gX=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if gX=="primary":
     ctx=base
    elif gX=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   ck=False;lit,pos2=qx(sq[ctx],pos,r0[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qx(qC,pos,p7)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(po):
     ok=False
     break
    d=po[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if n0:
    po=[d]+[x for x in po if x!=d];po=po[:n0]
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
def jV(sQ,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 sG=sum(sQ.get(x,0)for x in alphabet)
 if rest<=0 or sG<=0:
  return q
 raw={x:rest*sQ.get(x,0)/sG for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-sQ.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oz(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jC=False,n0=3,fse_l=4096,hj="fse",
 iL=4,header_mode="primary",p6=15,hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hk:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qK=[];sd=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sd.append((start,arg))
  else:
   n9=sd[0][0]if sd else start
   qK.append((n9,list(sd),ell,arg));sd=[]
 if sd:
  qK.append((sd[0][0],list(sd),0,0))
 fI=[];i9=[]
 for _s,lits,_ell,_d in qK:
  for pos1,sym in lits:
   fI.append(pos1);i9.append(sym)
 lit_n=len(i9);lit_freq=Counter(i9);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=jV(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,64 if p6 is
   None else p6)
  for pos1,sym in zip(fI,i9):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  iZ=list(i9);fse_ok=True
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
   x=i9[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fI[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;iZ=[]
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
   iZ.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and iZ==i9 and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qK})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qK);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qK if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qK if ell);ring=[]
 ring_hits=[0]*n0;explicit=0;repeat_n=0;lR=[]
 for _s,_lits,ell,d in qK:
  if not ell:
   lR.append(None)
   continue
  if n0 and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  lR.append(sym)
  if n0:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:n0]
 lI={s for s in lR if s}
 of_alphabet=([("R",k+1)for k in range(n0)if("R",k+1)in lI
  ]+sorted((s for s in lI if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in lR if s)
 limit=64 if p6 is None else p6
 ll_lengths=bz(ll_freq,ll_alphabet,limit)
 ml_lengths=bz(ml_freq,ml_alphabet,limit)
 of_lengths=bz(of_freq,of_alphabet,limit)
 pU=jT(ll_lengths,ll_alphabet)
 p9=jT(ml_lengths,ml_alphabet)
 qi=jT(of_lengths,of_alphabet)
 cn=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+iL*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cn)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qI=0;ky=0;kd=[];iR=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qK,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=lR[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+iR
  if ell:
   kt=start+ll
   for j in range(ell):
    allocated[kt-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kt-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;ky+=charge
  qI+=ll_len+ml_len+of_len;kd.append(pU[ll])
  if ell:
   kd.append(p9[ell]);kd.append(qi[of_sym])
  kq=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kq,lit_nb,ll_len,ml_len,
   of_len,charge,ky))
  gZ=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gZ+=seq[cs-1:cs-1+ell]
  for x in set(gZ):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qI+=eob_len;kd.append(pU[("eob",)])
 bits="".join(kd);payload=lit_bits+qI
 rev_ll={c:x for x,c in pU.items()};rev_ml={c:x for x,c in p9.items()}
 rev_of={c:x for x,c in qi.items()}
 def qx(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nq=list(iZ);pos=0;ok=fse_ok;po=[]
 while ok:
  sym,pos2=qx(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nq):
   ok=False
   break
  decoded.extend(nq[:ll]);nq=nq[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qx(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qx(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(po):
    ok=False
    break
   d=po[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if n0:
   po=[d]+[x for x in po if x!=d];po=po[:n0]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nq and pos==qI==len(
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
def pX(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jC=False,hu=16,hj="fixed",lY=
 8,header_mode="primary",hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 width_v=max(1,mB(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hk:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qK=[];sd=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sd.append((start,arg))
  else:
   n9=sd[0][0]if sd else start
   qK.append((n9,list(sd),ell,arg));sd=[]
 if sd:
  qK.append((sd[0][0],list(sd),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qK for _p,sym in lits)
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def m3(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ky=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qK,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*m3(ll);ml_ext=8*m3(ell-4)if ell else 0
  qj=hu if ell else 0
  charge=(lY+ll_ext+ml_ext+qj+lit_bits);ky+=charge
  split["token"]+=lY;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qj;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kt=start+ll;per=(lY+ll_ext+ml_ext+qj)/ell
   for j in range(ell):
    allocated[kt-1+j]+=per;covered_counts[seq[kt-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,lY,lit_bits,ll_ext,ml_ext,
   qj,charge,ky))
  gZ=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gZ+=seq[cs-1:cs-1+ell]
  for x in set(gZ):
   covering_counts[x]+=1
 payload=ky;decoded=[]
 nq=[sym for _s,lits,_e,_d in qK for _p,sym in lits];ok=True
 for _start,lits,ell,d in qK:
  ll=len(lits)
  if ll>len(nq):
   ok=False
   break
  decoded.extend(nq[:ll]);nq=nq[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nq)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jA(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jC=False,mI="cheapest",hj="fixed",
 fO="primary",qR="primary",hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 width_v=max(1,mB(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hk:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mU=[];sd=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sd.append((start,arg))
  else:
   if sd:
    mU.append((sd[0][0],list(sd),0,0));sd=[]
   mU.append((start,[],ell,arg))
 if sd:
  mU.append((sd[0][0],list(sd),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mU for _p,sym in lits)
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oc(ll):
  if qR=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def iG(ell,d):
  if mI=="copy2":
   return 24,"copy_2"
  if mI=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fO!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ky=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(mU,1):
  if lits:
   ll=len(lits);tag=8*oc(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ky+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ky))
   gZ=[sym for _p,sym in lits]
  else:
   charge,label=iG(ell,d);ky+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ky))
   gZ=seq[start-1:start-1+ell]
  for x in set(gZ):
   covering_counts[x]+=1
 payload=ky;decoded=[]
 nq=[sym for _s,lits,_e,_d in mU for _p,sym in lits];ok=True
 for _start,lits,ell,d in mU:
  ll=len(lits)
  if ll>len(nq):
   ok=False
   break
  decoded.extend(nq[:ll]);nq=nq[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nq)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def p3(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jC=False,mI="cheapest",hj="fixed",
 header_mode="primary",qR="primary",hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 width_v=max(1,mB(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hk:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mU=[];sd=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sd.append((start,arg))
  else:
   if sd:
    mU.append((sd[0][0],list(sd),0,0));sd=[]
   mU.append((start,[],ell,arg))
 if sd:
  mU.append((sd[0][0],list(sd),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mU for _p,sym in lits)
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oc(ll):
  if qR=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def iG(ell,d):
  if mI=="medium":
   return 24,"medium_copy"
  if mI=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 k0=0
 if header_mode!="excluded":
  k0=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ky=0
 split={"header":k0//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":k0//2}
 for idx,(start,lits,ell,d)in enumerate(mU,1):
  if lits:
   ll=len(lits);tag=8*oc(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ky+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ky))
   gZ=[sym for _p,sym in lits]
  else:
   charge,label=iG(ell,d);ky+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ky))
   gZ=seq[start-1:start-1+ell]
  for x in set(gZ):
   covering_counts[x]+=1
 payload=ky;decoded=[]
 nq=[sym for _s,lits,_e,_d in mU for _p,sym in lits];ok=True
 for _start,lits,ell,d in mU:
  ll=len(lits)
  if ll>len(nq):
   ok=False
   break
  decoded.extend(nq[:ll]);nq=nq[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=k0+payload;ok=bool(ok and decoded==seq and not nq)
 return{"total":total,"header":k0,"preamble":k0,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def ny(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jC=False,qy=4,hj="fixed",header_mode=
 "primary",hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 width_v=max(1,mB(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hk:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;kZ=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ky=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];nZ= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;gZ=[arg]
  else:
   d=arg;pP=mB(ell)
   if qy>0 and d in ring:
    nZ=ring.index(d);charge=4+pP;split["rep_match"]+=charge
   else:
    nZ= -1;charge=20+pP;split["explicit_match"]+=charge
   if qy>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qy:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   gZ=seq[start-1:start-1+ell]
  ky+=charge
  elements.append((idx,kind,start,ell,d,nZ,charge,ky))
  for x in set(gZ):
   covering_counts[x]+=1
 payload=ky;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=kZ+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":kZ,"preamble":kZ,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def p1(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jC=False,sr=32,hj="fixed",header_mode=
 "primary",og=8,hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 width_v=max(1,mB(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hk:
   raw.append(("literal",i));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sr):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ky=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hz=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hz;split["control"]+=8;split["literal_payload"]+=hz
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   gZ=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,ky+charge))
  else:
   _k,start,d,ell=item
   if ell<=og:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gZ=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,ky+charge))
  ky+=charge
  for x in set(gZ):
   covering_counts[x]+=1
 payload=ky;decoded=[];ok=True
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
def nx(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jC=False,block=8,hj="fixed",header_mode=
 "primary",match_charge=16,hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 width_v=max(1,mB(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hk:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rN=len(raw)
 blocks=(rN+block-1)//block if rN else 0;full_blocks=rN//block
 partial_items=rN%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ky=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iz=block if idx<=full_blocks*block else partial_items
  lz=8.0/iz if iz else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lz
   allocated[start]+=charge;gZ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lz;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gZ=seq[start:start+ell]
  ky+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ky if ky!=int(ky)else int(
   ky)))
  for x in set(gZ):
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
def nA(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jC=False,block=8,hj="fixed",header_mode=
 "primary",match_charge=16,hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 width_v=max(1,mB(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hk:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=j2(seq,i,window,max_len,overlap,jC)
  g5=ell<min_match
  if lazy and not g5 and i+1<n:
   pv,_dn=j2(seq,i+1,window,max_len,overlap,jC)
   if pv>=ell+1:
    g5=True
  if g5:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rN=len(raw)
 blocks=(rN+block-1)//block if rN else 0;full_blocks=rN//block
 partial_items=rN%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ky=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iz=block if idx<=full_blocks*block else partial_items
  lz=8.0/iz if iz else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lz
   allocated[start]+=charge;gZ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lz;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gZ=seq[start:start+ell]
  ky+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ky if ky!=int(ky)else int(
   ky)))
  for x in set(gZ):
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
def gj(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def lm(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jC=False,block=8,hj="fixed",header_mode=
 "primary",match_charge=16,hk=False,co=None):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 width_v=max(1,mB(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hk:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=co if co else gj(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=j2(chunk,i,eff_w,cap,overlap,jC);g5=ell<min_match
   if lazy and not g5 and i+1<len(chunk):
    lb2=co if co else gj(i+1)
    pv,_dn=j2(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jC)
    if pv>=ell+1:
     g5=True
   if g5:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hj=="huffman":
  lit_lengths=bz(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 dS=[0]*len(chunks)
 for item in raw:
  dS[item[0]]+=1
 blocks=sum((c+block-1)//block for c in dS)
 full_blocks=sum(c//block for c in dS)
 partial_blocks=sum(1 for c in dS if c%block)
 partial_items=dS[-1]%block if dS else 0;pf=Counter()
 iA=[];k7=[]
 for item in raw:
  ci=item[0];hA=pf[ci];pf[ci]+=1;bi=hA//block
  k7.append((ci,bi))
 iy=Counter(k7);block_starts=[];jq=set()
 for item,key in zip(raw,k7):
  if key not in jq:
   jq.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ky=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 eP=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lz=8.0/iy[k7[idx-1]]
  hd=(16.0/dS[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lz+hd;allocated[start]+=charge
   gZ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lz+hd
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gZ=seq[start:start+ell]
  eP[ci]+=base;ky+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),ky if ky!=int(ky)else
   int(ky)))
  for x in set(gZ):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rh=(dS[ci]+block-1)//block
  eP[ci]+=8*rh+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),dS[ci],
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
def mk(of,ring,jm):
 if jm and of in ring:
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
 if jm:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def p5(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jC=False,jm=True,hj=
 "huffman",header_mode="primary",kL=0,hk=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 pJ={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mB(v))if v>1 else 1
 kf=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kf):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hk:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pJ[block[i]],None
     ))
    i+=1
    continue
   ell,d=j2(block,i,window,max_len,overlap,jC)
   g5=ell<min_match
   if lazy and not g5 and i+1<len(block):
    pv,_dn=j2(block,i+1,window,max_len,overlap,jC)
    if pv>=ell+1:
     g5=True
   if g5:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pJ[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mk(d,ring,jm);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 dR=[0]*len(kf)
 for item in raw:
  dR[item[0]]+=1
 ho=[];eL=[];block_headers=[]
 for bi in range(len(kf)):
  items=[r for r in raw if r[0]==bi];nE=Counter(r[9]for r in items)
  pQ=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=he(nE);ll,_,_=he(pQ)
  ho.append(ml);eL.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nE)+4*len(pQ))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ky=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 eO=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hj=="fixed":
   nD=width_v
  else:
   nD=ho[bi][sym]
  i7=eL[bi][ls]if ls is not None else 0
  kK=extra+(kL if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nD;split["length_tree"]+=i7
  split["extra_offset"]+=kK;iu=nD+i7+kK
  element_bases.append(iu)
  hd=(block_headers[bi]/dR[bi]if dR[
   bi]else 0.0)
  charge=iu+hd
  if kind=="literal":
   allocated[start]+=charge;gZ=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gZ=seq[start:start+ell]
  eO[bi]+=iu;ky+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),ky if ky!=int(
   ky)else int(ky)))
  for x in set(gZ):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kf):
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
     if jm:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jm:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),dR[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),eO[bi])for bi in range(len(
  kf)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kf),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in ho),"length_distinct":sum(
  len(x)for x in eL),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bO(ss):
 bits=bin(ss+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kg(seq,block_size=4096,sH=True,sI=True,sJ=True
 ,eR=False,group_size=50,header_mode="primary",iU=
 False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq))
 kf=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];r3=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hc=0;ky=0.0;decoded=[];ok=True
 for bi,block in enumerate(kf):
  base=bi*block_size;eC=gq(set(block));sent=ju(block)
  if eR:
   alphabet=[sent]+eC
  else:
   alphabet=eC+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sH:
   ext=block+[sent];order=bX([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   iH=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   iH=[base+j for j in range(len(block))]
  if sI:
   mtf=lD(last,alphabet)
  else:
   mtf=[]
  r3.extend(mtf)
  dC=([ln for val,ln in su(mtf)if val==0]if sI
   else[])
  zero_runs.extend(dC);coded=[]
  if sI:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sJ:
     ss=1
     while j+ss<len(mtf)and mtf[j+ss]==0:
      ss+=1
     cover=tuple(range(j,j+ss))
     for sym in bO(ss):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=ss
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;iE=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;iE=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if iU:
   width=max(1,mB(iE))if iE>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    iE)}
   lW=0
  else:
   lengths=bz(freq,list(range(iE)),20);lW=5
   qt=lengths[0]
   for sym in range(iE):
    lW+=1+2*abs(lengths[sym]-qt);qt=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(iE))
  groups= -(-len(coded)//group_size);hc+=groups;fT=3+15+groups
  i2=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  kr=sum(lengths[sym]for sym,_k,_c in coded)
  qk=(i2+fT+lW);block_headers.append(i2)
  block_overheads.append(qk);split["block_header"]+=i2
  split["selector"]+=fT;split["table_header"]+=lW
  split["coded"]+=kr
  per_block.append((bi,len(block),a_size,primary_index,len(
   dC),len(coded),groups,qk+kr))
  spread=(qk+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qk/len(coded);ky+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),ky if ky!=int(ky)else
    int(ky)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);n2=set()
   for j in cover:
    pos=iH[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;n2.add(seq[pos])
   for x in n2:
    covering_counts[x]+=1
  if sI:
   for j,v in enumerate(mtf):
    if v==0 and iH[j]is not None:
     covered_counts[seq[iH[j]]]+=1
  sD=[sym for sym,_k,_c in coded]
  if iU:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sD)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=jT(lengths,list(range(iE)))
   bitstr="".join(codes[sym]for sym in sD)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sD or consumed!=kr:
   ok=False
  if sI:
   r4=[];sd=[]
   for sym in got:
    if sym==eob:
     break
    if sJ and sym in(0,1):
     sd.append(sym)
     continue
    if sd:
     ss=sum((d+1)*(1<<k)for k,d in enumerate(sd))
     r4.extend([0]*ss);sd=[]
    r4.append(0 if sym==0 else sym-1)
   if sd:
    ss=sum((d+1)*(1<<k)for k,d in enumerate(sd))
    r4.extend([0]*ss)
   lst=list(alphabet);pN=[]
   for idx in r4:
    x=lst[idx];pN.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   pN=[alphabet[sym]for sym in got if sym!=eob]
  if sH:
   starts={}
   for pos,x in enumerate(sorted(pN,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in pN:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   mH=[];idx=primary_index
   for _ in range(len(pN)):
    mH.append(pN[idx]);idx=lf[idx]
   sm=mH[::-1];mw=sm[:-1]
   if sm!=ext:
    ok=False
  else:
   mw=pN
  if mw!=block:
   ok=False
  decoded.extend(mw)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kf),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":r3,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hc,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dA(value):
 return 8*(-(-max(1,value.bit_length())//7))
def sR(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jC=False,qy=4,cS=
 False,cx=True,km="choice",container_mode=
 "primary",fJ=2):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 wlit=max(1,mB(v))if v else 0
 ko=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;ky=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(ko):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=j2(chunk,i,window,max_len,overlap,jC)
   g5=ell<min_match
   if lazy and not g5 and i+1<m:
    pv,_dn=j2(chunk,i+1,window,max_len,overlap,jC)
    if pv>=ell+1:
     g5=True
   if g5:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];lY=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=fJ+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pP=mB(ell)
    if qy>0 and arg in ring:
     slot=ring.index(arg);charge=4+pP;tkind="rep_match"
    else:
     slot= -1;charge=20+pP;tkind="explicit_match"
    if qy>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qy:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lY+=charge
  props=8 if(cx or ci==0)else 0;jb=40+props
  hn=lY+32;f1=24;eY=m*wlit
  if km=="uncompressed":
   choice="uncompressed"
  elif km=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jb+hn<=f1+
    eY else"uncompressed")
  if cS or ci==0:
   reset="dict+state+props"
  elif cx:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   i2=jb;hz=hn
  else:
   i2=f1;hz=eY;reset="uncompressed"
  chunk_headers+=i2;chunk_payloads+=hz
  sx=(f1+eY-i2-hz)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   i2,hz,sx))
  counts[choice+"_chunk"]+=1;spread=i2/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kD=32/m
   for t in range(m):
    allocated[base+t]+=kD
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;ky+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ky))
    element_bases.append(charge);gZ=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(gZ):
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
   ky+=hz
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hz,ky))
   element_bases.append(hz)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kj=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kj)//8
  )
 varints=(dA(1),dA(unpadded),dA(n)
  )
 ni=8+sum(varints);k5=ni+(-ni)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kj,"index":k5,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(ko),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
d5=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
db=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
da=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cz=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cG(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(d5)-1):
  if d5[idx]<=ml<d5[idx+1]:
   return(257+idx,d5[idx],db[idx])
 return 285,258,0
def b3(of):
 of=min(max(of,1),32768)
 for idx in range(len(da)-1):
  if da[idx]<=of<da[idx+1]:
   return(idx,da[idx],cz[idx])
 return(29,da[29],cz[29])
def mh(lengths):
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
def na(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jC=False,ke="dynamic",container_mode="primary",
 jd=None,cq=0):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 wlit=max(1,mB(v))if v else 0
 if jd:
  chunks=[seq[i:i+jd]for i in range(0,n,jd)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ky=0;decoded=[];ok=True;pA=tuple(0 for _ in range(286))
 kQ=tuple(0 for _ in range(30));pz=tuple(0 for _ in range(19))
 m5=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jd if jd else 0);m=len(chunk)
  eE=gq(set(chunk))
  sym_of={x:i for i,x in enumerate(eE)};raw=[]
  if ke=="stored":
   raw=[]
  elif ke=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=j2(chunk,i,window,max_len,overlap,jC);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pv,_dn=j2(chunk,i+1,window,max_len,overlap,jC
      )
     if pv>=ell+1:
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
    ll_freq[cG(ell)[0]]+=1;dist_freq[b3(arg)[0]]+=1
  if ke!="stored":
   ll_freq[256]+=1
  if ke in("dynamic","static"):
   hl=bz(ll_freq,list(range(286)),15)
   eG=bz(dist_freq,list(range(30)),15)
  elif ke=="fixed":
   hl={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eG={x:5 for x in range(30)}
  else:
   hl={x:0 for x in range(286)};eG={x:0 for x in range(30)}
  rS=[hl[x]for x in range(286)]
  mO=[eG[x]for x in range(30)]
  if ke in("dynamic","static"):
   rle=mh(rS+mO);rl=Counter(sym for sym,_t,_e in rle)
   gT=bz(rl,list(range(19)),7)
   table=sum(gT[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ke=="fixed":
   rle=[];gT={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gT={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pA=tuple(rS);kQ=tuple(mO)
   pz=tuple(gT[x]for x in range(19));m5=list(rle)
  lY=0;lC=0;hp=0
  if ke=="stored":
   lY=m*wlit;ky+=lY
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lY,
    ky))
   element_bases.append(lY)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hl[sym_of[arg]];lC+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cG(ell);dsym,_db,dextra=b3(arg)
     charge=(hl[lsym]+lextra+eG[dsym]+dextra);hp+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gZ=chunk[start:start+ell]
     for x in set(gZ):
      covering_counts[x]+=1
     for x in gZ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lY+=charge;ky+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ky))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  px=(0 if ke=="stored"else hl[256])
  if ke!="stored":
   ky+=px
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,px,
    ky))
   element_bases.append(px);counts["eob"]+=1
  if ke=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lY+px))%8
  gzip_header=80+cq;trailer=64;fX=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fX=0
  hr=(gzip_header+block_header+fX+lY+
   px+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=fX;split["tokens"]+=lY;split["eob"]+=px
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lC+hp,lC,hp
   ,gzip_header,block_header,fX,lY,px,padding,
   trailer,hr))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pA
  ,"dist_lengths":kQ,"cl_lengths":pz,"rle":m5,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def ox(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jC=False,ke="dynamic",container_mode="primary",
 jd=None,cq=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 wlit=max(1,mB(v))if v else 0
 if jd:
  chunks=[seq[i:i+jd]for i in range(0,n,jd)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ky=0;decoded=[];ok=True;pA=tuple(0 for _ in range(286))
 kQ=tuple(0 for _ in range(30));pz=tuple(0 for _ in range(19))
 m5=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jd if jd else 0);m=len(chunk)
  eE=gq(set(chunk))
  sym_of={x:i for i,x in enumerate(eE)};raw=[]
  if ke=="stored":
   raw=[]
  elif ke=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=j2(chunk,i,window,max_len,overlap,jC);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pv,_dn=j2(chunk,i+1,window,max_len,overlap,jC
      )
     if pv>=ell+1:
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
    ll_freq[cG(ell)[0]]+=1;dist_freq[b3(arg)[0]]+=1
  if ke!="stored":
   ll_freq[256]+=1
  if ke in("dynamic","static"):
   hl=bz(ll_freq,list(range(286)),15)
   eG=bz(dist_freq,list(range(30)),15)
  elif ke=="fixed":
   hl={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eG={x:5 for x in range(30)}
  else:
   hl={x:0 for x in range(286)};eG={x:0 for x in range(30)}
  rS=[hl[x]for x in range(286)]
  mO=[eG[x]for x in range(30)]
  if ke in("dynamic","static"):
   rle=mh(rS+mO);rl=Counter(sym for sym,_t,_e in rle)
   gT=bz(rl,list(range(19)),7)
   table=sum(gT[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ke=="fixed":
   rle=[];gT={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gT={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pA=tuple(rS);kQ=tuple(mO)
   pz=tuple(gT[x]for x in range(19));m5=list(rle)
  lY=0;lC=0;hp=0
  if ke=="stored":
   lY=m*wlit;ky+=lY
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lY,
    ky))
   element_bases.append(lY)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hl[sym_of[arg]];lC+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cG(ell);dsym,_db,dextra=b3(arg)
     charge=(hl[lsym]+lextra+eG[dsym]+dextra);hp+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gZ=chunk[start:start+ell]
     for x in set(gZ):
      covering_counts[x]+=1
     for x in gZ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lY+=charge;ky+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ky))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  px=(0 if ke=="stored"else hl[256])
  if ke!="stored":
   ky+=px
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,px,
    ky))
   element_bases.append(px);counts["eob"]+=1
  if ke=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lY+px))%8
  zlib_header=16+cq;trailer=32;fX=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fX=0
  hr=(zlib_header+block_header+fX+lY+
   px+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=fX;split["tokens"]+=lY;split["eob"]+=px
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lC+hp,lC,hp
   ,zlib_header,block_header,fX,lY,px,padding,
   trailer,hr))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pA
  ,"dist_lengths":kQ,"cl_lengths":pz,"rle":m5,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def q4(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jC=False,ke="dynamic",container_mode="primary",
 jd=None,cq=0):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 wlit=max(1,mB(v))if v else 0
 if jd:
  chunks=[seq[i:i+jd]for i in range(0,n,jd)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 ky=0;decoded=[];ok=True;pA=tuple(0 for _ in range(286))
 kQ=tuple(0 for _ in range(30));pz=tuple(0 for _ in range(19))
 m5=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jd if jd else 0);m=len(chunk)
  eE=gq(set(chunk))
  sym_of={x:i for i,x in enumerate(eE)};raw=[]
  if ke=="stored":
   raw=[]
  elif ke=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=j2(chunk,i,window,max_len,overlap,jC);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pv,_dn=j2(chunk,i+1,window,max_len,overlap,jC
      )
     if pv>=ell+1:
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
    ll_freq[cG(ell)[0]]+=1;dist_freq[b3(arg)[0]]+=1
  if ke!="stored":
   ll_freq[256]+=1
  if ke in("dynamic","static"):
   hl=bz(ll_freq,list(range(286)),15)
   eG=bz(dist_freq,list(range(30)),15)
  elif ke=="fixed":
   hl={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eG={x:5 for x in range(30)}
  else:
   hl={x:0 for x in range(286)};eG={x:0 for x in range(30)}
  rS=[hl[x]for x in range(286)]
  mO=[eG[x]for x in range(30)]
  if ke in("dynamic","static"):
   rle=mh(rS+mO);rl=Counter(sym for sym,_t,_e in rle)
   gT=bz(rl,list(range(19)),7)
   table=sum(gT[sym]+extra for sym,_t,extra in rle);block_header=74
  elif ke=="fixed":
   rle=[];gT={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gT={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pA=tuple(rS);kQ=tuple(mO)
   pz=tuple(gT[x]for x in range(19));m5=list(rle)
  lY=0;lC=0;hp=0
  if ke=="stored":
   lY=m*wlit;ky+=lY
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lY,
    ky))
   element_bases.append(lY)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hl[sym_of[arg]];lC+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cG(ell);dsym,_db,dextra=b3(arg)
     charge=(hl[lsym]+lextra+eG[dsym]+dextra);hp+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gZ=chunk[start:start+ell]
     for x in set(gZ):
      covering_counts[x]+=1
     for x in gZ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lY+=charge;ky+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ky))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  px=(0 if ke=="stored"else hl[256])
  if ke!="stored":
   ky+=px
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,px,
    ky))
   element_bases.append(px);counts["eob"]+=1
  if ke=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lY+px))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cq if mi==0 else 0;fX=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   fX=0
  hr=(local_header+central_directory+eocd+extra+block_header+
   fX+lY+px+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=fX;split["tokens"]+=lY;split["eob"]+=px
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lC+hp,lC,hp
   ,local_header,block_header,fX,lY,px,padding,
   central_directory,eocd,extra,hr))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pA
  ,"dist_lengths":kQ,"cl_lengths":pz,"rle":m5,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if ke=="stored"else 8)}
hX=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def ib(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(hX,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fj(header):
 return sum(header)
def qS(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kH=None):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if kH:
  chunks=[seq[i:i+kH]for i in range(0,n,kH)]or[[]]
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
 fx=0;iO=0
 if fmt in("pax","longname"):
  fx=1;iO=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 dF=0;fp=0;eD=0;i2=0;dG=0
 ky=0;decoded=[];ok=True;g8=None;kR=0;qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   qP=m*wlit;data_bytes=dict_bytes+(qP+7)//8;data_bits=qP
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  gQ=((data_bytes+511)//512)*512 if data_bytes else 0
  mz=gQ-data_bytes
  hdr=ib(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   g8=hdr;kR=data_bytes
  i2+=4096;dG+=8*gQ;dF+=data_bits
  fp+=byte_pad;eD+=mz;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=gQ//512
  nQ.append((ei,m,fmt,data_mode,m,4096,8*gQ,8*mz+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   ky+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 pw=8*512*end_blocks
 subtotal_bytes=512*fx+(512 if fx else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in nQ)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jj=8*record_bytes;kK=8*iO;mZ=len(chunks)
 split={"header_name":800*mZ,"header_rest":3296*mZ,
  "extra_entry":kK,"data_bits":dF,"dictionary":8*
  dict_bytes*mZ if data_mode=="dictionary"else 0,"byte_padding":
  fp,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in nQ)),"end_blocks":pw,"record_padding":
  jj}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dF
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
 checksum=fj(g8)if g8 else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":mZ,
  "chunk_size":kH or 0,"window":blocking,"per_chunk":tuple(
  nQ),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dG,"packed_bytes":
  dG//8,"metadata":{"bytes":total_bytes,"pack":mZ,
  "unpack":end_blocks,"files":mZ+fx,"name_bytes":len(
  name)},"lit_bits":dF,"rep_bits":fp,"exp_bits":
  split["block_padding"],"uncomp_bits":jj,"files":mZ+
  fx,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":kR,
  "data_blocks_bytes":((kR+511)//512)*512 if kR else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
f8=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gc(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mf(fmt,k1,qb):
 total=k1+qb+1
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
def mK(seq,fmt="newc",trailer=True,archive_block=512,nJ=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kH=None):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if kH:
  chunks=[seq[i:i+kH]for i in range(0,n,kH)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  name=b"x"
 elif nJ=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 dF=0;fp=0;ky=0;decoded=[];ok=True;qp=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 kS=();kR=0;iS=0;eI=0;subtotal_bytes=0
 def iO(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def mo(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=iO(kind)
  hdr,_vals=gc(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mf(fmt,len(hdr),len(ename));dpad=eo(fmt,len(edata))
  sF=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sF
  subtotal_bytes+=sF;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  mo(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  hdr,vals=gc(name,data_bytes,fmt=fmt,check=check)
  npad=mf(fmt,len(hdr),len(name));dpad=eo(fmt,data_bytes)
  if ei==0:
   kS=vals;kR=data_bytes;iS=check;eI=dpad
  rW=6 if fmt!="binary"else 2;split["header_magic"]+=8*rW
  split["header_fields"]+=8*(len(hdr)-rW);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  iK=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=iK
  dF+=data_bits;fp+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nQ.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 if extra_entry=="hardlink":
  mo("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gc(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mf(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  ig=(-subtotal_bytes)%archive_block
 else:
  ig=0
 split["archive_padding"]=8*ig;total=sum(split.values())
 hz=dF
 if container_mode=="data_only":
  total=hz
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
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mZ=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mZ,"chunk_size":kH or 0,"window":archive_block,
  "per_chunk":tuple(nQ),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(kR+eI),
  "packed_bytes":kR+eI,"metadata":{"bytes":
  total_bytes,"pack":mZ,"unpack":1 if trailer else 0,"files":
  mZ+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dF,"rep_bits":fp,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  mZ+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":iS,"check_hex":"%08x"%iS,
  "data_bytes":kR,"data_padded_bytes":kR+eI,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":ig,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":kS,
  "header_hex":tuple("%08x"%x for x in kS),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":nQ[0][5]//8 if nQ else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jH=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
md=b"!<arch>\n";dY=b"!<thin>\n"
def jR(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def ga(data_bytes):
 return data_bytes%2
def rf(seq,fmt="primary",nJ="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kH=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if kH:
  chunks=[seq[i:i+kH]for i in range(0,n,kH)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="x/"
 elif nJ=="no_slash":
  member_name="identifiers"
 elif nJ=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 dF=0;fp=0;ky=0;decoded=[];ok=True;qp=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 kS=();fB=();kR=0;eI=0;kM=()
 fy=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mp(jB):
  nonlocal kM,fy
  hdr,vals,renders=jR("//",len(jB),mtime=mtime,uid=uid,
   gid=gid)
  dpad=ga(len(jB));sF=60+len(jB)+dpad
  split["extra_member"]+=8*sF;counts["extra_member"]+=1;kM=vals
  fy=renders
 if fmt=="gnu"or nJ=="long":
  mp((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=jR("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;kM=vals
  fy=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
   name_field="#1/11";lT=data_bytes+11;split["extra_member"]+=88
   dpad=ga(lT)
  elif fmt=="gnu"or nJ=="long":
   name_field="/0";lT=data_bytes;dpad=ga(data_bytes)
  else:
   name_field=member_name;lT=data_bytes;dpad=ga(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=jR(name_field,lT,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   kS=vals;fB=renders;kR=data_bytes;eI=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dF+=data_bits
  fp+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  nQ.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 total=sum(split.values());hz=0 if fmt=="thin"else dF
 if container_mode=="data_only":
  total=hz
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
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mZ=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mZ,"chunk_size":kH or 0,"window":68,"per_chunk":tuple(
  nQ),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else kR)+
  eI),"packed_bytes":(0 if fmt=="thin"else kR)+
  eI,"metadata":{"bytes":total_bytes,"pack":mZ,
  "unpack":extra_n,"files":mZ+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dF,"rep_bits":fp,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":mZ+
  extra_n,"extra_n":extra_n,"archive_blocks":mZ+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":kR,"check_hex":str(
  kR).ljust(10),"data_bytes":kR,"data_padded_bytes":
  kR+eI,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":eI,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":kS,
  "header_hex":fB,"trailer_vals":kM,"trailer_hex":
  fy,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
d9=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dc=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mn(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gp(value):
 return len(mn(value))
def j6(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def j5(fields):
 size=len(fields);body=mn(size)+fields;crc=j6(body)
 return crc.to_bytes(4,"little")+body,crc,size
def du(solid=False):
 fields=(mn(1)+mn(0)+mn(1 if solid else 0))
 return j5(fields)
def eu():
 fields=(mn(5)+mn(0)+mn(0))
 return j5(fields)
def dt(name,data_bytes,qX=None):
 if qX is None:
  qX=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,qX,32,0,2,len(name_b))
 fields=b"".join(mn(x)for x in vals)+name_b;block,crc,size=j5(fields)
 renders=tuple(tuple(mn(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gp(size)),("type",1),(
  "header_flags",1),("data_size",gp(data_bytes)),("file_flags",
  1),("unpacked_size",gp(qX)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gp(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qv(seq,rar4=False,solid=False,extra_block=None,nJ=
 "primary",container_mode="primary",data_mode="wlit",kH=None,
 fW=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if kH or fW:
  size=kH or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="x"
 elif nJ=="long":
  member_name="a"*101
 elif nJ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 dF=0;fp=0;ky=0;decoded=[];ok=True;qp=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 iQ={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*iQ[extra_block];counts["extra_member"]+=1
 first={};sO=len(chunks)if fW else 1;n6=7 if rar4 else 8
 lw=13 if rar4 else 8;split["signature"]+=8*n6*sO
 split["main_header"]+=8*lw*sO;split["end_header"]+=64*sO
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  directory=nJ=="directory";stored=0 if directory else data_bytes
  qX=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dt(member_name,stored,
   qX)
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
  dF+=data_bits;fp+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nQ.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 total=sum(split.values())
 hz=0 if nJ=="directory"else dF
 if container_mode=="data_only":
  total=hz
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  mR=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in mR)
  for k in mR:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mZ=len(chunks);total_bytes=total//8
 main_block,main_crc,ly=du(solid)
 mX,rB,mY=eu()
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mZ,"chunk_size":(kH or 4096)if(kH or
  fW)else 0,"window":51,"per_chunk":tuple(nQ),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":mZ,"unpack":extra_n,
  "files":mZ+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dF,"rep_bits":fp,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":mZ+extra_n,"extra_n"
  :extra_n,"archive_blocks":mZ+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mn(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+mZ+extra_n+(2*(sO-1)if fW else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,ly,rB,mY),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,mY,rB),
  "trailer_hex":tuple(tuple(mn(x))for x in(5,0,0)),"magic":
  dc if rar4 else d9,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dZ=tuple(b"MSCF")
def oQ(value):
 return int(value).to_bytes(2,"little")
def oR(value):
 return int(value).to_bytes(4,"little")
def o9(seq,f0=0,reserved_area=False,nS=False,
 set_id=0,nh=0,nJ="primary",container_mode="primary",
 data_mode="wlit",kH=None,iV=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH or iV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="x"
 elif nJ=="long":
  member_name="a"*101
 elif nJ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=nJ=="directory";files=len(chunks)
 folders=files if iV else 1
 iO=12 if reserved_area else 24 if nS else 0
 extra_n=1 if reserved_area else 2 if nS else 0
 flags=0x0004 if reserved_area else 0x0003 if nS else 0
 coff_files=36+iO+8*folders;gS=16+len(member_name)+1
 data_start=coff_files+gS*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nQ=[];kn=[];dF=0
 fp=0;ky=0;decoded=[];ok=True;qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dF+=data_bits;fp+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nQ.append((ei,m,"cab",data_mode,m,8*gS,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 total_blocks=sum(r["blocks"]for r in kn)
 hK=sum(r["stored"]for r in kn)
 total_bytes=data_start+hK+8*total_blocks;folder_starts=[]
 cursor=data_start
 if iV:
  for row in kn:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bJ=[r["blocks"]for r in kn]if iV else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if nS else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dF,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fp}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hz=0 if directory else dF
 if container_mode=="data_only":
  total=hz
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
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0]
 iT=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nh,folder_starts[0],total_blocks,f0,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(oR(total_bytes)),tuple(oR(
  coff_files)),tuple(oR(folder_starts[0])),tuple(oQ(
  total_blocks)),tuple(oQ(f0)),tuple(oR(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(nQ)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oR(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hK,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,iT,iT,first["blocks"]),
  "trailer_hex":(tuple(oR(0)),tuple(oQ(iT)),tuple(
  oQ(iT))),"magic":dZ,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":gS,
  "trailer_padded":8,"member_name":member_name,"end_magic":(f0
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bJ),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
q7=(0x60,0xEA)
def oO(value):
 return int(value).to_bytes(2,"little")
def oP(value):
 return int(value).to_bytes(4,"little")
def oN(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def o3(seq,method=0,m6=None,extended=False,dB=0
 ,file_comment=0,nJ="primary",container_mode="primary",data_mode=
 "wlit",kH=None):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="x"
 elif nJ=="long":
  member_name="a"*101
 elif nJ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gD="identifiers.arj";directory=nJ=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lx={"volume":0x04,"chapter":0x08}.get(m6,0)
 file_flags=0x01 if m6=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if dB else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gD)+1+dB+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nQ=[];kn=[];dF=0
 fp=0;ky=0;decoded=[];ok=True;qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dF+=data_bits;fp+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nQ.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 hK=sum(r["stored"]for r in kn)
 total_bytes=main_block+files*file_block+hK+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gD),"main_name_nul":8
  ,"main_comment":8*dB,"main_comment_nul":8,"main_crc":32,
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
  directory else dF,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fp,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hz=0 if directory else dF
 if container_mode=="data_only":
  total=hz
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
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0];archive_blocks=files+2
 lv=(oO(0xEA60)+oO(30)+bytes([30,11,1,2,lx,0,
  2,0])+oP(0)+oP(0)+oP(total_bytes)+oP(0)+
  oO(0)+oO(0)+bytes([0,0]))
 assert len(lv)==34
 main_crc=oN(lv+gD.encode()+b"\x00"+b"c"*
  dB+b"\x00")
 kO=(oO(0xEA60)+oO(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+oP(0)+oP(first["stored"])+
  oP(first["stored"])+oP(oN(first["payload"]))+oO
  (0)+oO(0x20)+oO(0))
 assert len(kO)==34
 file_crc=oN(kO+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lx,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  oN(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lv),tuple(gD.encode()),(0,),tuple(
  oP(main_crc)),tuple(kO),tuple(member_name.encode()),(0,),
  tuple(oP(file_crc)),tuple(oO(0xEA60)+oO(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(nQ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oP(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hK,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lx,file_flags),"trailer_hex":(
  tuple(oO(0xEA60)),tuple(oO(0)),tuple(oP(main_crc))),
  "magic":q7,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lx,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
hW="-lh0-"
def oV(value):
 return int(value).to_bytes(2,"little")
def oW(value):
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
def fb(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def pR(seq,method="-lh0-",level=1,fw=None,nJ=
 "primary",container_mode="primary",data_mode="wlit",kH=None):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="x"
 elif nJ=="long":
  member_name="a"*101
 elif nJ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=nJ=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fb(fw)
 extra_n=1 if fw else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 ct=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 kn=[];dF=0;fp=0;ky=0;decoded=[];ok=True
 qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dF+=data_bits;fp+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nQ.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 hK=sum(r["stored"]for r in kn)
 total_bytes=files*header_block+hK+1;rJ=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rJ*files,"os_id":8*rJ*files,"extended_size":16*rJ*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dF,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fp,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hz=0 if directory else dF
 if container_mode=="data_only":
  total=hz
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
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0];archive_blocks=files+1
 crc16=j1(first["payload"])
 body=(method.encode()+oW(first["stored"])+oW(first["stored"]
  )+oW(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(oV(crc16)+b"U"+oV(len(extended_data)))
 assert len(body)==ct;checksum=sum(body)%256
 lT=(oV(ct)if level==2 else bytes([
  ct]))
 header_bytes=(lT+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(ct,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(lT),(checksum,),tuple(method.encode()),tuple(
  oW(first["stored"])),tuple(member_name.encode()),tuple(oV(
  crc16)),(0x55,)if level else(),tuple(oV(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(nQ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hK,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  oV(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
hS=2;hR=0x1A
def oL(value):
 return int(value).to_bytes(2,"little")
def oM(value):
 return int(value).to_bytes(4,"little")
def jS(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def o2(seq,method=2,nJ="primary",container_mode="primary",
 data_mode="wlit",kH=None):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="x"
 elif nJ=="long13":
  member_name="a"*13
 elif nJ=="truncated":
  member_name=("a"*101)[:13]
 elif nJ=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kN=member_name[:13];r8=13-len(kN)
 directory=nJ=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nQ=[];kn=[];dF=0
 fp=0;ky=0;decoded=[];ok=True;qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dF+=data_bits;fp+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nQ.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 hK=sum(r["stored"]for r in kn)
 total_bytes=files*header_block+hK+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kN)*
  files,"nul_padding":8*r8*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dF,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fp,
  "end_marker":16}
 total=sum(split.values());hz=0 if directory else dF
 if container_mode=="data_only":
  total=hz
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
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0];archive_blocks=files+1
 crc16=jS(first["payload"]);field=kN.encode()+bytes(r8)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+oM(first["stored"])+
  oL(0x0021)+oL(0)+oL(crc16)+oM(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kN,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kN),r8,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(oM(first["stored"
  ])),tuple(oL(0x0021)),tuple(oL(crc16)),tuple(oM(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(nQ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hK,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,r8,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(oL(crc16))),"magic":(
  0x1A,method),"namesize":len(kN),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kN),r8),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
hY=0;oI=0xFDC4A7DC
def oZ(value):
 return int(value).to_bytes(2,"little")
def o0(value):
 return int(value).to_bytes(4,"little")
def j9(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def ka(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def q5(seq,method=0,nJ="primary",container_mode="primary",
 data_mode="wlit",kH=None,dB=0,fu=0,
 sN=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="x"
 elif nJ=="long13":
  member_name="a"*13
 elif nJ=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kN=member_name[:13];r8=13-len(kN);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if dB else 0)+(1 if fu else 0)+(1 if
  sN else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nQ=[];kn=[];dF=0
 fp=0;ky=0;decoded=[];ok=True;qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dF+=data_bits;fp+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nQ.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 hK=sum(r["stored"]for r in kn)
 iO=dB+files*(fu+sN)
 total_bytes=archive_block_bytes+dB+files*header_block+iO\
  -dB+hK
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kN)*files,
  "nul_padding":8*r8*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  iO,"data_bits":0 if directory else dF,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fp}
 total=sum(split.values());hz=0 if directory else dF
 gC=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 kG=tuple(k for k in split if k not in gC and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hz
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gC)
  for k in gC:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in kG)
  for k in kG:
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
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0];archive_blocks=files+1
 crc16=j9(first["payload"]);field=kN.encode()+bytes(r8)
 assert len(field)==13;first_offset=archive_block_bytes+dB;offsets=[]
 pos=first_offset
 for r in kn:
  offsets.append(pos);pos+=header_block+sN+fu+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=j9(first["payload"])
 crc32=ka(first["payload"])
 bF=archive_block_bytes if dB else 0
 cm=(offsets[0]+header_block+sN if fu else
  0)
 next_offset=offsets[1]if files>1 else 0
 fo=(o0(oI)+o0(first_offset)+o0(0)+
  bytes([2,10])+o0(bF)+oZ(dB)+
  bytes(12)+bytes(2))
 assert len(fo)==34
 iK=(o0(oI)+o0(next_offset)+o0(offsets[0
  ])+oZ(0x0021)+oZ(0)+oZ(crc16)+o0(first["stored"
  ])+o0(first["stored"])+bytes([2,10,deleted,0])+o0(
  cm)+oZ(fu)+field+bytes([sN,0])+
  o0(crc32)+bytes(1))
 assert len(iK)==header_block;header_bytes=fo+iK
 checksum=crc16
 header_vals=(oI,first_offset,0,2,10,bF,
  dB,12,oI,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cm,
  fu,kN,sN,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kN),r8,13,method)
 header_hex=(tuple(o0(oI)),tuple(o0(first_offset)),
  tuple(o0(0)),(2,),(10,),tuple(o0(bF)),
  tuple(oZ(dB)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (o0(oI)),tuple(o0(next_offset)),tuple(o0(
  offsets[0])),tuple(oZ(0x0021)),tuple(oZ(0)),tuple(oZ(
  crc16)),tuple(o0(first["stored"])),tuple(o0(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(o0(cm)),tuple(
  oZ(fu)),tuple(field),(sN,),(0,),tuple(o0(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(nQ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hK,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,r8,files)
  ,"trailer_hex":((0,),tuple(field),tuple(oZ(crc16))),"magic":(
  oI,),"namesize":len(kN),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kN),r8),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jM=b"PACK"
def oX(value):
 return int(value).to_bytes(4,"little")
def qn(seq,nJ="primary",container_mode="primary",data_mode=
 "wlit",kH=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="x"
 elif nJ=="long56":
  member_name="a"*56
 elif nJ=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kN=member_name[:56];r8=56-len(kN);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 kn=[];dF=0;fp=0;ky=0;decoded=[];ok=True
 qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dF+=data_bits;fp+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nQ.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 hK=sum(r["stored"]for r in kn);iO=0
 total_bytes=archive_block_bytes+hK+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kN)*files,"nul_padding":8*r8*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dF,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fp}
 total=sum(split.values());hz=dF
 gC=("magic","directory_offset","directory_length")
 kG=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hz
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gC)
  for k in gC:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kG)
  for k in kG:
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
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0];archive_blocks=files+1
 field=kN.encode()+bytes(r8);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kn:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kn:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fo=(jM+oX(dir_offset)+oX(dir_length))
 assert len(fo)==12
 iK=(field+oX(offsets[0])+oX(first["stored"]))
 assert len(iK)==header_block;header_bytes=fo+iK
 header_vals=("PACK",dir_offset,dir_length,kN,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kN),r8,56,0,layout,data_mode)
 header_hex=(tuple(jM),tuple(oX(dir_offset)),tuple(oX
  (dir_length)),tuple(field),tuple(oX(offsets[0])),tuple(oX(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(nQ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hK,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,r8,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kN),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kN),r8),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
jO=b"PWAD"
def oY(value):
 return int(value).to_bytes(4,"little")
def qZ(seq,nJ="primary",lu="primary",container_mode=
 "primary",data_mode="wlit",kH=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="X"
 elif nJ=="lower":
  member_name="identifi"
 elif nJ=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kN=member_name[:8];r8=8-len(kN)
 magic=b"IWAD"if lu=="iwad"else jO;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 kn=[];dF=0;fp=0;ky=0;decoded=[];ok=True
 qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dF+=data_bits;fp+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nQ.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 hK=sum(r["stored"]for r in kn);iO=0
 total_bytes=archive_block_bytes+hK+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kN)*files,"nul_padding":8*
  r8*files,"extra_entry":0,"data_bits":dF,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fp}
 total=sum(split.values());hz=dF
 gC=("magic","numlumps","infotableofs")
 kG=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hz
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gC)
  for k in gC:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kG)
  for k in kG:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0];archive_blocks=files+1
 field=kN.encode()+bytes(r8);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kn:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kn:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fo=(magic+oY(files)+oY(dir_offset))
 assert len(fo)==12
 iK=(oY(offsets[0])+oY(first["stored"])+field)
 assert len(iK)==header_block;header_bytes=fo+iK
 header_vals=(magic.decode(),files,dir_offset,kN,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kN),r8,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(oY(files)),tuple(oY(
  dir_offset)),tuple(oY(offsets[0])),tuple(oY(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(nQ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hK,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,r8,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kN),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kN),r8),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
d4=b"KenSilverman"
def oS(value):
 return int(value).to_bytes(4,"little")
def pE(seq,nJ="primary",qM="primary",container_mode=
 "primary",data_mode="wlit",kH=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="X.DAT"
 elif nJ=="lower":
  member_name="identifi.dat"
 elif nJ=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kN=member_name[:12];r8=12-len(kN)
 signature=b"kensilverman"if qM=="lower_sig"else d4;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 kn=[];dF=0;fp=0;ky=0;decoded=[];ok=True
 qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dF+=data_bits;fp+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nQ.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 hK=sum(r["stored"]for r in kn);iO=0
 total_bytes=archive_block_bytes+hK+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kN)*files
  ,"nul_padding":8*r8*files,"size":32*files,"extra_entry":0,
  "data_bits":dF,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fp}
 total=sum(split.values());hz=dF
 gC=("signature","numfiles");kG=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hz
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gC)
  for k in gC:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kG)
  for k in kG:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0];archive_blocks=files+1
 field=kN.encode()+bytes(r8);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in kn:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in kn:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fo=(signature+oS(files));assert len(fo)==16
 iK=(field+oS(first["stored"]));assert len(iK)==header_block
 header_bytes=fo+iK
 header_vals=(signature.decode(),files,dir_offset,kN,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kN),r8,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oS(files)),tuple(oS(
  dir_offset)),tuple(field),tuple(oS(first["stored"])),tuple(
  oS(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(nQ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hK,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,r8,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kN),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kN),r8),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
d6=b"DHF"
def oT(value):
 return int(value).to_bytes(4,"little")
def pH(seq,nJ="primary",qM="primary",container_mode=
 "primary",data_mode="wlit",kH=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 size=kH
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nJ=="short":
  member_name="X.DAT"
 elif nJ=="lower":
  member_name="identifiers.d"
 elif nJ=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kN=member_name[:13];r8=13-len(kN)
 signature=b"dhf"if qM=="lower_sig"else d6;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nQ=[]
 kn=[];dF=0;fp=0;ky=0;decoded=[];ok=True
 qp=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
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
  kn.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dF+=data_bits;fp+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nQ.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
   elements.append((len(elements)+1,ei,"literal",qp+t+1,1,(x,index[
    x]),charge,ky))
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
  qp+=m
 hK=sum(r["stored"]for r in kn);iO=0
 total_bytes=archive_block_bytes+hK+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kN)*files
  ,"nul_padding":8*r8*files,"size":32*files,"extra_entry":0,
  "data_bits":dF,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fp}
 total=sum(split.values());hz=dF
 gC=("signature","numfiles");kG=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hz
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gC)
  for k in gC:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kG)
  for k in kG:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hz
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kn[0];archive_blocks=files+1
 field=kN.encode()+bytes(r8);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in kn:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in kn:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fo=(signature+oT(files));assert len(fo)==7
 iK=(field+oT(first["stored"]));assert len(iK)==header_block
 header_bytes=fo+iK
 header_vals=(signature.decode(),files,dir_offset,kN,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kN),r8,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oT(files)),tuple(oT(
  dir_offset)),tuple(field),tuple(oT(first["stored"])),tuple(
  oT(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hz,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(nQ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hK,"packed_bytes":hK,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dF,"rep_bits":
  fp,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hK,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,r8,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kN),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kN),r8),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
hV=b"(This file must be converted with BinHex 4.0)"
e2=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(e2)==64;assert len(hV)==45
def jX(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dk(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gh(data):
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
def jY(data,qH):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qH and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pI(seq,ii="primary",line_mode="lf",wrap=64,nJ=
 "primary",oi="primary",fS="empty",qG="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if nJ=="short":
  member_name="X.DAT"
 elif nJ=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oh="BINA"if oi=="bina_muse"else"TEXT"
 rp="MUSE"if oi=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qA=payload if fS=="copy"else b"";name_bytes=member_name.encode()
 k2=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oh.
  encode()+rp.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qA).to_bytes(4,"big"))
 kY=jX(k2);pn=jX(payload)
 hD=jX(qA);header=k2+kY.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pn.to_bytes(2,"big")+qA+hD.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=k2+payload+qA
 else:
  binary=(header+payload+pn.to_bytes(2,"big")+qA+hD
   .to_bytes(2,"big"))
 gN=len(binary)
 if qG=="run":
  rle,escaped=gh(binary)
 else:
  rle,escaped=dk(binary)
 n1=len(rle);encoded_chars=(8*n1+5)//6
 qm=encoded_chars*6-8*n1
 acc=int.from_bytes(rle,"big")<<qm if n1 else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(e2[(acc>>shift)&63])
 rA="".join(chars).encode();assert len(rA)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rA[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 la=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=hV
 if ii in("no_banner","banner_excluded"):
  ij=b"";ih=0;eB=0
 elif ii=="banner_no_lf":
  ij=banner;ih=8*len(banner);eB=0
 else:
  ij=banner+eol;ih=8*len(banner);eB=8*len(eol)
 if ii=="colons_lfs_excluded":
  text=banner+rA
  split={"banner":ih,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(ij+b":"+body+b":"+eol)
  split={"banner":ih,"banner_lf":eB,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*la,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if ii not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if ii=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif ii=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if ii!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rA:
   ok=False
  rev={c:i for i,c in enumerate(e2)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qm and value&((1<<qm)-1):
   ok=False
  qF=(value>>qm).to_bytes(n1,"big")if n1 else b""
  if qF!=rle:
   ok=False
  iv=jY(qF,qG=="run")
  if iv!=binary:
   ok=False
  if container_mode=="no_header":
   fork=iv[:data_bytes]if iv else b""
   rest=iv[data_bytes:]if iv else b""
   if len(rest)!=4+len(qA):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pn:
    ok=False
   elif rest[2:2+len(qA)]!=qA:
    ok=False
   elif int.from_bytes(rest[2+len(qA):],"big")!=hD:
    ok=False
  elif container_mode=="no_crcs":
   fork=iv[len(k2):len(k2)+data_bytes]if iv else b""
   if iv[:len(k2)]!=k2:
    ok=False
  else:
   if iv[:len(header)]!=header:
    ok=False
   fork=iv[len(header):len(header)+data_bytes]if iv else b""
   tail=iv[len(header)+data_bytes:]if iv else b""
   if len(tail)!=4+len(qA):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pn:
    ok=False
   elif tail[2:2+len(qA)]!=qA:
    ok=False
   elif int.from_bytes(tail[2+len(qA):],"big")!=hD:
    ok=False
   if jX(k2)!=kY:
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(hV.decode(),member_name,0,oh,rp,0,
  data_bytes,len(qA),kY,pn,hD,gN,
  n1,escaped,encoded_chars,la,qm,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oh.encode()),tuple(rp.
  encode()),tuple(kY.to_bytes(2,"big")),tuple(pn.to_bytes(2
  ,"big")),tuple(hD.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qA)),("encoded_chars",encoded_chars),("lines"
  ,la))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":nQ,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*n1,"packed_bytes":n1,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":i2,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gN,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gN,"archive_pad_bytes":qm,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(kY,pn,
  hD,escaped),"trailer_hex":(tuple(kY.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(hV.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  la,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rA}
def cf(data,ov):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if ov=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def ce(chars,ov):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if ov=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qY(seq,nR="644",nJ="primary",line_mode="lf",
 ov="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if nJ=="short":
  member_name="X.DAT"
 elif nJ=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nR;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 i4=f"begin {perm} {member_name}";i3=i4.encode()+eol
 ou=b"`"if ov=="backtick"else b" ";zero_line=ou+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lE=len(chunks);ft=[];m8=0;space_count=0;kA=[]
 for chunk in chunks:
  enc,pad,spaces=cf(chunk,ov);m8+=pad
  space_count+=spaces;ft.append(enc)
  if container_mode=="length_excluded":
   kA.append(enc)
  else:
   kA.append(bytes([32+len(chunk)])+enc)
 rA=b"".join(ft);encoded_chars=len(rA)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qc=container_mode in("no_header_end","header_end_excluded")
 kU=b""if qc else i3;kV=b""if qc else end_line
 body=b"".join(line+eol for line in kA)
 text=kU+body+zero_line+kV
 split={"header":0 if qc else 8*len(i4),"header_lf":0 if
  qc else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lE,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lE,"zero_line":8*len(zero_line),
  "end_line":0 if qc else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hy=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=ou:
    length=raw[0]-32;rz=4*((length+2)//3)
    kl=ce(raw[1:1+rz],ov)
    if kl is None or length<1:
     ok=False
     break
    parts.append(kl[:length]);raw=raw[1+rz:]
   if raw!=ou:
    ok=False
   hy=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=ou:
    ok=False;dE=lines
   else:
    dE=lines[:-1]
   if len(dE)!=lE:
    ok=False
   parts=[]
   for line in dE:
    if container_mode=="length_excluded":
     kl=ce(line,ov)
     if kl is None:
      ok=False;kl=b""
     parts.append(kl)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kl=ce(line[1:],ov)
     if kl is None:
      ok=False;kl=b""
     parts.append(kl[:length])
   hy=b"".join(parts)
   if container_mode=="length_excluded":
    hy=hy[:data_bytes]
  if hy!=payload:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"uue",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,int(perm),ov,chunk_size,
  data_bytes,lE,len(i3),encoded_chars,m8,byte_pad
  ,len(text),lE,lE,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(i4.encode()),tuple(ou),tuple(b"end"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("chunks",
  lE),("encoded_chars",encoded_chars),("length_chars",lE)
  ,("text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nQ,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*m8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+m8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+m8,"archive_pad_bytes":m8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lE,encoded_chars,m8,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"crc32":0,
  "archive_block_bytes":len(i3)+len(zero_line)+len(end_line),
  "dir_offset":len(i3),"dir_length":lE,"offsets":(len(
  i3),),"header_bytes":i3,"uue_text":text,"uue_data":
  payload,"uue_encoded":rA}
f5=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cj(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jG=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jG+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(f5[group])
 return bytes(out),pad,jG
def cg(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in f5:
    group=f5.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def q1(seq,nR="644",nJ="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if nJ=="short":
  member_name="X.DAT"
 elif nJ=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nR;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 i4=f"begin {perm} {member_name}";i3=i4.encode()+eol
 ou=b" "if alphabet_mode=="uue"else b"+";zero_line=ou+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lE=len(chunks);ft=[];m8=0;zero_count=0;kA=[]
 for chunk in chunks:
  enc,pad,zeros=cj(chunk,alphabet_mode);m8+=pad
  zero_count+=zeros;ft.append(enc)
  if container_mode=="length_excluded":
   kA.append(enc)
  else:
   if alphabet_mode=="uue":
    i8=bytes([32+len(chunk)])
   else:
    i8=f5[len(chunk):len(chunk)+1]
   kA.append(i8+enc)
 rA=b"".join(ft);encoded_chars=len(rA)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qc=container_mode in("no_header_end","header_end_excluded")
 kU=b""if qc else i3;kV=b""if qc else end_line
 body=b"".join(line+eol for line in kA)
 text=kU+body+zero_line+kV
 split={"header":0 if qc else 8*len(i4),"header_lf":0 if
  qc else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lE,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lE,"zero_line":8*len(zero_line),
  "end_line":0 if qc else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hy=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=ou:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in f5:
     length=f5.index(raw[0])
    else:
     length= -1
    rz=4*((length+2)//3)
    kl=cg(raw[1:1+rz],alphabet_mode)
    if kl is None or length<1:
     ok=False
     break
    parts.append(kl[:length]);raw=raw[1+rz:]
   if raw!=ou:
    ok=False
   hy=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=ou:
    ok=False;dE=lines
   else:
    dE=lines[:-1]
   if len(dE)!=lE:
    ok=False
   parts=[]
   for line in dE:
    if container_mode=="length_excluded":
     kl=cg(line,alphabet_mode)
     if kl is None:
      ok=False;kl=b""
     parts.append(kl)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in f5:
      length=f5.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kl=cg(line[1:],alphabet_mode)
     if kl is None:
      ok=False;kl=b""
     parts.append(kl[:length])
   hy=b"".join(parts)
   if container_mode=="length_excluded":
    hy=hy[:data_bytes]
  if hy!=payload:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"xxe",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lE,len(i3),encoded_chars,m8,byte_pad
  ,len(text),lE,lE,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(i4.encode()),tuple(ou),tuple(b"end"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("chunks",
  lE),("encoded_chars",encoded_chars),("length_chars",lE)
  ,("text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nQ,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*m8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+m8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+m8,"archive_pad_bytes":m8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lE,encoded_chars,m8,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"crc32":0,
  "archive_block_bytes":len(i3)+len(zero_line)+len(end_line),
  "dir_offset":len(i3),"dir_length":lE,"offsets":(len(
  i3),),"header_bytes":i3,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rA,"xxe_alphabet":f5}
def gB(payload,line_size,iM,container_mode):
 pj={0,10,13,61}
 if iM=="tab":
  pj=pj|{9}
 emitted=bytearray();ol=0;rE=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;o4=len(emitted)%line_size==0
  lc=(o4 and c in(32,46)and iM!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);ol+=1
  elif c in pj or lc:
   emitted.append(61);emitted.append((c+64)%256);rE+=1
   if lc and c not in pj:
    line_start_escapes+=1
  else:
   emitted.append(c);ol+=1
 return(bytes(emitted),ol,rE,line_start_escapes)
def bs(emitted,container_mode):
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
def os(seq,line_size=128,nJ="primary",line_mode="crlf",
 iM="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gq(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mB(v))if v else 0
 if nJ=="short":
  member_name="X.DAT"
 elif nJ=="lower":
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
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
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
  i4=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  i4=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 iX=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  iX+=f" pcrc32={crc32:08x}"
 i3=i4.encode()+eol;iW=iX.encode()+eol
 emitted,ol,rE,line_start_escapes=gB(payload,
  line_size,iM,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"unescaped_bytes":8*ol,
  "escape_introducers":8*(rE-line_start_escapes),"escaped_bytes":8*(
  rE-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*nL,"footer":0 if qc else 8
  *len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   if f"size={data_bytes}"not in i4:
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   if f"crc32={crc32:08x}"not in iX:
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;nY=len(emitted)
   while nY>0:
    take=min(line_size,nY);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);nY-=take
   if pos!=len(raw):
    ok=False
   g6=b"".join(parts)
  elif not eol:
   g6=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g6=b"".join(rows)
  if g6!=emitted:
   ok=False
  hy=bs(g6,container_mode)
  if hy is None:
   ok=False;hy=b""
  if hy!=payload:
   ok=False
  if binascii.crc32(hy)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"yenc",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,iM,line_size,
  data_bytes,nL,len(i3),len(emitted),rE,byte_pad,len
  (text),ol,nL,len(emitted),len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"=yend"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("emitted_bytes",len(emitted)),("escape_count",rE),(
  "text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rE,"archive_pad_bytes":rE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(emitted),rE,
  line_start_escapes),"trailer_hex":(tuple(iW),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(i3),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(i3),
  "main_block":len(i3),"file_block":len(i3),"crc32":
  crc32,"archive_block_bytes":len(i3)+len(iW),
  "dir_offset":len(i3),"dir_length":nL,"offsets":(len(
  i3),),"header_bytes":i3,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oF=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
oG=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def eg(payload,alphabet_mode,hx,container_mode):
 alphabet=oG if alphabet_mode=="urlsafe"else oF;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kz=len(chars);lJ=(-kz)%4
 if hx=="none"or container_mode=="padding_excluded":
  nN=0
 else:
  nN=lJ
 rA=("".join(chars)+"="*nN).encode()
 return rA,kz,nN
def a4(rA,alphabet_mode):
 alphabet=oG if alphabet_mode=="urlsafe"else oF
 try:
  text=rA.decode("ascii")
 except Exception:
  return None
 qO=text.rstrip("=");nN=len(text)-len(qO)
 if nN>2 or"="in qO:
  return None
 if nN and len(text)%4:
  return None
 if len(qO)%4==1:
  return None
 if any(c not in alphabet for c in qO):
  return None
 padded=qO+"="*((-len(qO))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iq(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,nN=eg(payload,alphabet_mode,
  hx,container_mode)
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"encoded_data_chars":8*kz,
  "padding_chars":8*nN,"encoded_line_crlfs":8*len(eol)*nL,
  "footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=a4(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"base64",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,len(rA),len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("padding_count",nN),(
  "text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"base64_text":text,"base64_data":payload,"base64_encoded":
  rA}
oD=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oB=("0123456789ABCDEFGHIJKLMNOPQRSTUV");me={0:0,1:2,2:4,3:5,4:7,5:8}
oC={0:0,2:6,4:4,5:3,7:1}
def ec(payload,alphabet_mode,hx,container_mode):
 alphabet=oB if alphabet_mode=="hex"else oD;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=me[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kz=len(chars);lJ=(-kz)%8
 if hx=="none"or container_mode=="padding_excluded":
  nN=0
 else:
  nN=lJ
 rA=("".join(chars)+"="*nN).encode()
 return rA,kz,nN
def a0(rA,alphabet_mode):
 alphabet=oB if alphabet_mode=="hex"else oD
 try:
  text=rA.decode("ascii").upper()
 except Exception:
  return None
 qO=text.rstrip("=");nN=len(text)-len(qO)
 if"="in qO:
  return None
 rem=len(qO)%8
 if rem not in oC:
  return None
 if nN and(len(text)%8 or nN!=oC[rem]):
  return None
 if any(c not in alphabet for c in qO):
  return None
 padded=qO+"="*((-len(qO))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def il(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,nN=ec(payload,alphabet_mode,
  hx,container_mode)
 if label_mode=="lower_encoded":
  rA=rA.lower()
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"encoded_data_chars":8*kz,
  "padding_chars":8*nN,"encoded_line_crlfs":8*len(eol)*nL,
  "footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=a0(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"base32",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,len(rA),len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("padding_count",nN),(
  "text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"base32_text":text,"base32_data":payload,"base32_encoded":
  rA}
_B16="0123456789ABCDEF";jI="0123456789abcdef"
def eb(payload,alphabet_mode,hx,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rA="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rA=" ".join(pairs)
 elif alphabet_mode=="colon":
  rA=":".join(pairs)
 elif alphabet_mode=="0x":
  rA="".join("0x"+p for p in pairs)
 else:
  rA="".join(pairs)
 raw=rA.encode()
 return raw,len(raw),0
def aZ(rA,alphabet_mode):
 try:
  text=rA.decode("ascii")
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
 alphabet=jI if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def ik(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,nN=eb(payload,alphabet_mode,
  hx,container_mode)
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"encoded_data_chars":8*kz,
  "padding_chars":8*nN,"encoded_line_crlfs":8*len(eol)*nL,
  "footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=aZ(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"base16",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,len(rA),len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("padding_count",nN),(
  "text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"base16_text":text,"base16_data":payload,"base16_encoded":
  rA}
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
def eh(payload,alphabet_mode,hx,container_mode):
 groups=ej(payload,alphabet_mode)
 if alphabet_mode=="space":
  rA=b" ".join(groups)
 else:
  rA=b"".join(groups)
 return rA,len(rA),0
def a5(rA,alphabet_mode):
 try:
  text=rA.decode("ascii")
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
def ir(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  i4="<~";iX="~>"
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,nN=eh(payload,alphabet_mode,
  hx,container_mode)
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"encoded_data_chars":8*kz,
  "padding_chars":8*nN,"encoded_line_crlfs":8*len(eol)*nL,
  "footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=a5(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"base85",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,len(rA),len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("padding_count",nN),(
  "text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"base85_text":text,"base85_data":payload,"base85_encoded":
  rA}
oE=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
hT=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
hU=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cB(alphabet_mode):
 if alphabet_mode=="flickr":
  return hT
 if alphabet_mode=="ripple":
  return hU
 return oE
def ee(payload,alphabet_mode,hx,container_mode):
 alpha=cB(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jy="".join(reversed(digits));rA=alpha[0]*zeros+jy
 if alphabet_mode=="space":
  groups=[rA[i:i+8]for i in range(0,len(rA),8)];rA=" ".join(groups)
 raw=rA.encode()
 return raw,len(raw)-zeros,zeros
def a2(rA,alphabet_mode):
 try:
  text=rA.decode("ascii")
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
 alpha=cB(alphabet_mode)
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
def io(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,nN=ee(payload,alphabet_mode,
  hx,container_mode)
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"encoded_data_chars":8*kz,
  "padding_chars":8*nN,"encoded_line_crlfs":8*len(eol)*nL,
  "footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=a2(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"base58",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,len(rA),len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("padding_count",nN),(
  "text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"base58_text":text,"base58_data":payload,"base58_encoded":
  rA}
f7=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
jL=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
jK=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cC(alphabet_mode):
 if alphabet_mode=="upper":
  return jL
 if alphabet_mode=="lower":
  return jK
 return f7
def ef(payload,alphabet_mode,hx,container_mode):
 alpha=cC(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jy="".join(reversed(digits));rA=alpha[0]*zeros+jy
 if alphabet_mode=="space":
  groups=[rA[i:i+8]for i in range(0,len(rA),8)];rA=" ".join(groups)
 raw=rA.encode()
 return raw,len(raw)-zeros,zeros
def a3(rA,alphabet_mode):
 try:
  text=rA.decode("ascii")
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
 alpha=cC(alphabet_mode)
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
def ip(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,nN=ef(payload,alphabet_mode,
  hx,container_mode)
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"encoded_data_chars":8*kz,
  "padding_chars":8*nN,"encoded_line_crlfs":8*len(eol)*nL,
  "footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=a3(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"base62",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,len(rA),len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("padding_count",nN),(
  "text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"base62_text":text,"base62_data":payload,"base62_encoded":
  rA}
jJ=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def ed(payload,alphabet_mode,hx,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jJ[d]for d in digits);i+=2
 kW=len(chars);hH=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jJ[d]for d in digits);hH=2
 rA="".join(chars)
 if alphabet_mode=="space":
  groups=[rA[j:j+8]for j in range(0,len(rA),8)];rA=" ".join(groups)
  if groups:
   kW+=len(groups)-1
 raw=rA.encode()
 return raw,kW,hH
def a1(rA,alphabet_mode):
 try:
  text=rA.decode("ascii")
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
 if any(c not in jJ for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jJ.index(c)for c in text];raw=bytearray()
 pD=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pD,3):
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
def im(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,nN=ed(payload,alphabet_mode,
  hx,container_mode)
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"full_pair_chars":8*kz,
  "final_single_byte_chars":8*nN,"encoded_line_crlfs":8*len(eol)*
  nL,"footer":0 if qc else 8*len(iX),"footer_crlf":
  0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=a1(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"base45",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,rA.count(b" "),len(iW),len
  (iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("final_single_byte_chars",
  nN),("space_chars",rA.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"base45_text":text,"space_chars":rA.count(b" "),
  "base45_data":payload,"base45_encoded":rA}
jP=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def ic(payload,alphabet_mode,hx,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 nN=(-len(data))%4;padded=data+bytes(nN);chars=[]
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
  chars.extend(jP[d]for d in digits)
 rA="".join(chars)
 if alphabet_mode=="space":
  groups=[rA[j:j+8]for j in range(0,len(rA),8)];rA=" ".join(groups)
 raw=rA.encode()
 return raw,len(raw),nN
def bE(rA,alphabet_mode):
 try:
  text=rA.decode("ascii")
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
 if any(c not in jP for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[jP.index(c)for c in text];raw=bytearray()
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
def q3(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,nN=ic(payload,alphabet_mode,
  hx,container_mode)
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"encoded_chars":8*kz,
  "encoded_line_crlfs":8*len(eol)*nL,"footer":0 if qc else 8
  *len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=bE(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)<kI:
   ok=False
  if any(hy[kI:]):
   ok=False
  hy=hy[:kI]
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"z85",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,rA.count(b" "),len(iW),len
  (iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("zero_pad_bytes",nN),
  ("space_chars",rA.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"z85_text":text,"space_chars":rA.count(b" "),
  "z85_data":payload,"z85_encoded":rA}
e0=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def e3(mode):
 if mode=="rev_alpha":
  return e0[::-1]
 return e0
def bL(data,mode):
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
def ek(payload,alphabet_mode,hx,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rA,stats=bL(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rA[j:j+8]for j in range(0,len(rA),8)];rA=" ".join(groups)
 raw=rA.encode()
 return raw,len(raw),stats
def a6(rA,alphabet_mode):
 try:
  text=rA.decode("ascii")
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
 back=bytes(raw);again,_stats=bL(back,alphabet_mode)
 if again!=text:
  return None
 return back
def it(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats=ek(payload,alphabet_mode,
  hx,container_mode)
 (ri,rj,pair_count,final_n,final_b,nN)=stats
 if line_size:
  lines=[rA[i:i+line_size]for i in range(0,len(rA),line_size)]
 else:
  lines=[rA]if rA else[]
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=b"".join(line+eol for line in lines)
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"encoded_chars":8*kz,
  "encoded_line_crlfs":8*len(eol)*nL,"footer":0 if qc else 8
  *len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  if not eol:
   g7=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nL:
    ok=False
   g7=b"".join(rows)
  if g7!=rA:
   ok=False
  hy=a6(g7,alphabet_mode)
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"base91",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),len(rA),nN,byte_pad,
  len(text),kz,nL,rA.count(b" "),len(iW),len
  (iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",len(rA)),("final_flush_chars",
  nN),("space_chars",rA.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",ri),("chunk14_count",rj),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,len(rA),nN,kz)
  ,"trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"base91_text":text,"space_chars":rA.count(b" "),
  "base91_data":payload,"base91_encoded":rA}
def h8(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=h8(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mm(data,i,cur,limit,mode):
 b=data[i];ln=h8(data,i,cur,limit,mode)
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
   tok,kind=mm(data,i,len(cur),limit,mode)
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
def j4(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return et(data,alphabet_mode,line_size,eol)
def do(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nn):
   return None
  pe=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rn=row[:-1]
   else:
    rn=row
   if rn[-1:]in(b" ",b"\t"):
    return None
   pe.append(rn)
 else:
  pe=[];pos=0
  for j,ln in enumerate(nn):
   rn=body[pos:pos+ln]
   if len(rn)!=ln:
    return None
   pos+=ln
   if j<len(nn)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rn[-1:]in(b" ",b"\t"):
    return None
   pe.append(rn)
  if pos!=len(body):
   return None
 if[len(c)for c in pe]!=nn:
  return None
 text=b"".join(pe)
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
def sj(seq,line_size=76,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=j4(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"literal_chars":8*np,"escaped_triplets"
  :24*m0,"literal_space_tab":8*ja,"escaped_space_tab":24*
  iN,"soft_breaks":8*nN,"soft_break_crlfs":8*len(eol)*
  nN,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qc
  else 8*len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=do(g7,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"qp",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("soft_breaks",nN),(
  "literal_space_tab",ja),("text_bytes",len(text)),(
  "literal_count",np),("escaped_count",m0),(
  "escaped_space_tab",iN),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"qp_text":text,"space_chars":ja,"qp_data":payload,
  "qp_encoded":rA}
jN=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
oH=set(b"!$&'()*+,;=")
def gl(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jN:
  return True
 if mode=="subdelims"and byte in oH:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def j3(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gl(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dn(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=j3(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 nN=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],nN,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def h7(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dn(data,alphabet_mode,line_size,eol)
def cJ(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nn):
   return None
  pe=rows
 else:
  pe=[];pos=0
  for ln in nn:
   rn=body[pos:pos+ln]
   if len(rn)!=ln:
    return None
   pos+=ln;pe.append(rn)
  if pos!=len(body):
   return None
 if[len(c)for c in pe]!=nn:
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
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
  elif gl(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dn(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qo(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=h7(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"literal_chars":8*np,"percent_triplets"
  :24*m0,"line_crlfs":8*len(eol)*nN,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qc else 8*len(iX),
  "footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=cJ(g7,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"pct",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "space_count",ja),("text_bytes",len(text)),("literal_count",
  np),("escaped_count",m0),("plus_count",iN),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"pct_text":text,"space_chars":ja,"pct_data":
  payload,"pct_encoded":rA}
def go(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gn(data,mode):
 offset=go(mode)
 return"".join(chr(offset+byte)for byte in data)
def es(data,mode):
 mapped=gn(data,mode)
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
def cK(data,mode,line_size,eol):
 raw=es(data,mode);mapped=gn(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qe=len(mapped)-basic
 rL=raw.count(b"-");g9=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qe,rL,g9,nN,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gm(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cK(data,alphabet_mode,line_size,eol)
def b6(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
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
 offset=go(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cK(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nT(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=gm(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"punycode_body_chars":8*(kz-
  ja),"delimiter_hyphens":8*ja,"line_crlfs":8*len(eol)*
  nN,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qc
  else 8*len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=b6(g7,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"puny",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "delimiter_hyphens",ja),("text_bytes",len(text)),(
  "basic_count",np),("nonbasic_count",m0),(
  "first_hyphen_pos",iN),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"puny_text":text,"hyphen_chars":ja,"puny_data":
  payload,"puny_encoded":rA}
def gA(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gz(data,mode):
 offset=gA(mode)
 return"".join(chr(offset+byte)for byte in data)
q8=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gw(ch,mode):
 if mode=="optional":
  return ch in q8
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gy(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in q8:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in q8 and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def ey(data,mode):
 mapped=gz(data,mode)
 if mode=="optional":
  return gy(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def j8(raw,mode):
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
def cR(data,mode,line_size,eol):
 raw=ey(data,mode);mapped=gz(data,mode)
 direct=sum(1 for ch in mapped if gw(ch,mode));sA=len(mapped)-direct
 starts,terms=j8(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sA,len(starts),starts[0]if starts else-1,nN,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gx(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cR(data,alphabet_mode,line_size,eol)
def cd(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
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
 offset=gA(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cR(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def om(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=gx(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"utf7_body_chars":8*(kz-ja-
  lX),"shift_starts":8*ja,"shift_terminators":8*
  lX,"line_crlfs":8*len(eol)*nN,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qc else 8*len(iX),
  "footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=cd(g7,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"utf7",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "shift_starts",ja),("text_bytes",len(text)),("direct_count",
  np),("shifted_count",m0),("first_shift_pos",iN),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",lX),("shift_start_positions",n8),(
  "shift_terminator_positions",qT))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"utf7_text":text,"shift_chars":ja,"utf7_data":
  payload,"utf7_encoded":rA}
def gv(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gu(byte,mode):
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
 return"".join(gu(byte,mode)for byte in data).encode("ascii")
def j7(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nd=0;i=0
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
    nd+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 ms=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-ms-u_count-nd
 return(ms,u_count,esc,first,nd,tuple(dist),other)
def cQ(data,mode,line_size,eol):
 raw=ex(data,mode)
 (ms,u_count,esc,first,nd,dist,other)=j7(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ms,u_count,esc,first,nN,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nd,
  dist,other)
 return body,encoded_chars,stats,lines
def gs(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cQ(data,alphabet_mode,line_size,eol)
def cb(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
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
 back=bytes(out);again,_c,_s,_l=cQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oj(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=gs(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"backslash_chars":8*np,"u_chars":8*
  m0,"hex_digit_chars":8*lX,"other_body_chars":8*qT,
  "line_crlfs":8*len(eol)*nN,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=cb(g7,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"uesc",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("backslash_count"
  ,np),("u_count",m0),("first_escape_pos",iN),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lX),("hex_digit_distribution",n8),(
  "other_body_chars",qT))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"uesc_text":text,"escape_chars":ja,"uesc_data":
  payload,"uesc_encoded":rA}
def gf(byte,mode):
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
 return"".join(gf(byte,mode)for byte in data).encode("ascii")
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
def jW(raw,mode):
 dist=[0]*16;ent=0;first= -1;nd=0;amp=0;hash_count=0;x_count=0;semi=0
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
     nd+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nd-semi
 return(amp,hash_count,ent,first,nd,tuple(dist),other,x_count,semi
  )
def cH(data,mode,line_size,eol):
 raw=ep(data,mode)
 (amp,hash_count,ent,first,nd,dist,other,x_count,semi)=jW(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,nN,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nd,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def ge(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cH(data,alphabet_mode,line_size,eol)
def b4(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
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
 back=bytes(out);again,_c,_s,_l=cH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nc(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=ge(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,x_count,
  lQ)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"ampersand_chars":8*np,"hash_chars":8*
  m0,"x_chars":8*x_count,"hex_digit_chars":8*lX,
  "semicolon_chars":8*lQ,"other_body_chars":8*qT,
  "line_crlfs":8*len(eol)*nN,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=b4(g7,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"hent",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "entity_count",ja),("text_bytes",len(text)),("ampersand_count"
  ,np),("hash_count",m0),("first_entity_pos",iN),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lX),("hex_digit_distribution",n8),(
  "other_body_chars",qT),("x_count",x_count),("semicolon_count",
  lQ),("body_chars",kz))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"hent_text":text,"entity_chars":ja,"hent_data":
  payload,"hent_encoded":rA}
def h0(byte,mode):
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
 return"".join(h0(byte,mode)for byte in data).encode("ascii")
def gd(mode):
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
def mg(raw,mode):
 dist=[0]*16;ent=0;first= -1;nd=0;ms=0;rQ=0;space=0
 pat=gd(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ms+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));rQ+=lead
   for c in digits:
    nd+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ms-nd-space
 return(ms,rQ,ent,first,nd,tuple(dist),other,space,
  nd-rQ)
def df(data,mode,line_size,eol):
 raw=e4(data,mode)
 (ms,rQ,ent,first,nd,dist,other,space,qB)=mg(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ms,rQ,ent,first,nN,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nd,
  dist,other,space,qB)
 return body,encoded_chars,stats,lines
def hZ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return df(data,alphabet_mode,line_size,eol)
def cE(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gd(mode)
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
 back=bytes(out);again,_c,_s,_l=df(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pk(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=hZ(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,x_count,
  lQ)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"backslash_chars":8*np,
  "leading_zero_hex_digit_chars":8*m0,"other_hex_digit_chars":8*
  lQ,"space_chars":8*x_count,"other_body_chars":8*qT,
  "line_crlfs":8*len(eol)*nN,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=cE(g7,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"css",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("backslash_count"
  ,np),("leading_zero_hex_digit_count",m0),(
  "first_escape_pos",iN),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lX),(
  "hex_digit_distribution",n8),("other_body_chars",qT),(
  "space_count",x_count),("other_hex_digit_count",lQ),(
  "body_chars",kz))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"css_text":text,"escape_chars":ja,"css_data":
  payload,"css_encoded":rA}
def j0(byte,mode):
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
def gi(data,mode):
 return"".join(j0(byte,mode)for byte in data).encode("ascii")
def h5(mode):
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
def oU(raw,mode):
 dist=[0]*16;ent=0;first= -1;nd=0;ms=0;u_count=0;brace=0;m4=0
 pat=h5(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ms+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    m4+=1
   for c in digits:
    nd+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ms-u_count-brace-nd
 return(ms,u_count,ent,first,nd,tuple(dist),other,brace,
  m4)
def eq(data,mode,line_size,eol):
 raw=gi(data,mode)
 (ms,u_count,ent,first,nd,dist,other,brace,m4)=oU(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ms,u_count,ent,first,nN,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nd,
  dist,other,brace,m4)
 return body,encoded_chars,stats,lines
def jZ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eq(data,alphabet_mode,line_size,eol)
def dl(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=h5(mode)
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
def rO(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=jZ(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,x_count,
  lQ)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"backslash_chars":8*np,"u_chars":8*
  m0,"brace_chars":8*x_count,"hex_digit_chars":8*lX,
  "other_body_chars":8*qT,"line_crlfs":8*len(eol)*nN,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qc else 8*
  len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=dl(g7,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"js",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("backslash_count"
  ,np),("u_count",m0),("first_escape_pos",iN),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lX),("hex_digit_distribution",n8),(
  "other_body_chars",qT),("brace_count",x_count),(
  "first_hex_digit_one_count",lQ),("body_chars",kz))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"js_text":text,"escape_chars":ja,"js_data":payload
  ,"js_encoded":rA}
def fg(byte,mode):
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
def dv(data,mode):
 return"".join(fg(byte,mode)for byte in data).encode("ascii")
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
def h9(raw,mode):
 dist=[0]*16;ent=0;first= -1;nd=0;ms=0;x_count=0;brace=0;m4=0
 pat=ev(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ms+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    m4+=1
   for c in digits:
    nd+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ms-x_count-brace-nd
 return(ms,x_count,ent,first,nd,tuple(dist),other,brace,
  m4)
def b8(data,mode,line_size,eol):
 raw=dv(data,mode)
 (ms,x_count,ent,first,nd,dist,other,brace,m4)=h9(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ms,x_count,ent,first,nN,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nd,
  dist,other,brace,m4)
 return body,encoded_chars,stats,lines
def ff(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b8(data,alphabet_mode,line_size,eol)
def bU(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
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
 back=bytes(out);again,_c,_s,_l=b8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lN(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=ff(payload,alphabet_mode,
  line_size,eol)
 (np,m0,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,x_count,
  lQ)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"backslash_chars":8*np,"x_chars":8*
  m0,"brace_chars":8*x_count,"hex_digit_chars":8*lX,
  "other_body_chars":8*qT,"line_crlfs":8*len(eol)*nN,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qc else 8*
  len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=bU(g7,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"regex",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("backslash_count"
  ,np),("x_count",m0),("first_escape_pos",iN),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lX),("hex_digit_distribution",n8),(
  "other_body_chars",qT),("brace_count",x_count),(
  "first_hex_digit_one_count",lQ),("body_chars",kz))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"regex_text":text,"escape_chars":ja,"regex_data":
  payload,"regex_encoded":rA}
d7={}
def q6(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def f6(packed_bytes,n,coder="lzma2",nJ="identifiers",bcj
 =False,iP=False,files=1,folders=None,fC=None,
 ha=None):
 if folders is None:
  folders=1;fC=[packed_bytes];ha=[n]
 pack=(1+q6(0)+q6(folders)+1+sum(q6(x)for x in
  fC)+1+1+4*folders+1)
 if coder=="lzma1":
  gV=1+3+q6(5)+5
 elif coder=="copy":
  gV=1+1
 else:
  gV=1+1+q6(1)+1
 if bcj:
  gV+=1+4
 unpack=(1+1+q6(folders)+1+folders*(q6(2 if bcj else 1)+
  gV)+1+sum(q6(x)for x in ha)+(q6(n)if bcj
  else 0)+1+1+4*folders+1)
 if nJ=="none":
  name_prop=0;name_bytes=0
 elif nJ=="x":
  name_bytes=4;name_prop=1+q6(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+q6(1+24*files)+1+24*files
 kP=(1+q6(files)+name_prop+(32 if iP else 0)+1)
 total=1+1+pack+unpack+1+kP+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":kP,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jv(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jC=False,qy=4,coder="lzma2",
 container_mode="primary",nJ="identifiers",solid=None,bcj=False,
 iP=False):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 wlit=max(1,mB(v))if v else 0
 mT=chunk_size if coder=="lzma2"else max(1,n)
 ko=[seq[i:i+mT]for i in range(0,n,mT)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;c9=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;dM=0;hw=0
 packed_bits=0;ky=0;decoded=[];ok=True;fC=[]
 for ci,chunk in enumerate(ko):
  base=ci*mT;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;i2=0;counts["uncompressed_chunk"]+=1
   ky+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ky))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hw+=pad;packed_bits+=payload+pad
   fC.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,i2,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=j2(chunk,i,window,max_len,overlap,jC)
   g5=ell<min_match
   if lazy and not g5 and i+1<m:
    pv,_dn=j2(chunk,i+1,window,max_len,overlap,jC)
    if pv>=ell+1:
     g5=True
   if g5:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qy>0 else[];tokens=[];lY=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pP=mB(ell)
    if qy>0 and arg in ring:
     slot=ring.index(arg);charge=4+pP;tkind="rep_match"
    else:
     slot= -1;charge=20+pP;tkind="explicit_match"
    if qy>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qy:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lY+=charge
  if coder=="lzma1":
   choice="lzma";i2=0;payload=lY+32;pad=(-payload)%8;sx=0
   reset="lzma1"
  else:
   hn=lY+32;p2=(-hn)%8;eY=m*wlit
   l3=(-eY)%8
   if 48+hn+p2<=24+eY+l3:
    choice="lzma"
   else:
    choice="uncompressed"
   sx=(24+eY+l3-(48+hn+p2))
   if choice=="lzma":
    i2=48;payload=hn;pad=p2;reset="dict+state+props"
   else:
    i2=24;payload=eY;pad=l3;reset="uncompressed"
    sx= -sx
  chunk_headers+=i2;hw+=pad;packed_bits+=i2+payload+pad
  fC.append((i2+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   i2,payload,pad,sx))
  if choice=="lzma":
   c9+=lY;dM+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    ky+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ky))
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
   uncomp_bits+=payload;ky+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ky))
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
 if solid=="nonsolid"and len(ko)>1:
  end_control=8*len(ko)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=f6(packed_bytes,n,coder=coder,nJ=nJ,bcj=
   bcj,iP=iP,files=files,folders=len(ko)or 1,
   fC=fC or[0],ha=[len(c)for c in
   ko]or[0])
 else:
  meta=f6(packed_bytes,n,coder=coder,nJ=nJ,bcj=
   bcj,iP=iP,files=files)
 signature=256;fL=8*meta["bytes"]
 if container_mode=="encoded_header":
  rI=meta["bytes"];fF=24+8*rI+8
  enc=f6(fF//8,rI);mW=1+enc["pack"]+enc["unpack"]+1
  fL=8*mW+fF
  meta=dict(meta,bytes=mW,encoded_header_packed=fF)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fL=0
 elif container_mode=="no_container":
  signature=0;fL=0
 fZ=c9+uncomp_bits
 split={"signature":signature,"metadata":fL,"chunk_headers":
  chunk_headers,"tokens":fZ,"end_marker":dM,
  "padding":hw,"end_control":end_control}
 total=sum(split.values());payload=fZ+dM;header=total-payload
 fixed=total-fZ
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(ko),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
d7={}
def fi(byte,mode):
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
def dw(data,mode):
 return"".join(fi(byte,mode)for byte in data).encode("ascii")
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
def ia(raw,mode):
 dist=[0]*16;ent=0;first= -1;nd=0;dollar=0;quote=0;ms=0;u_count=0
 zero=0;one=0;pat=ew(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ms+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nd+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ms-u_count-zero-one-nd
 return(dollar,quote,ms,u_count,zero,one,ent,first,nd,tuple
  (dist),other)
def b9(data,mode,line_size,eol):
 raw=dw(data,mode)
 (dollar,quote,ms,u_count,zero,one,ent,first,nd,dist,other)\
  =ia(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ms,u_count,zero,one,ent,first,nN,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nd,dist,other)
 return body,encoded_chars,stats,lines
def fh(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b9(data,alphabet_mode,line_size,eol)
def bV(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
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
 back=bytes(out);again,_c,_s,_l=b9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lS(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=fh(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,np,u_count,zero_count,one_count,
  ja,iN,nN,jU,max_line_len,mean_line_len
  ,lX,n8,qT)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*np,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  lX,"other_body_chars":8*qT,"line_crlfs":8*len(eol)*
  nN,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qc
  else 8*len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=bV(g7,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"shell",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",np)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",iN),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lX),(
  "hex_digit_distribution",n8),("other_body_chars",qT),(
  "body_chars",kz))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"shell_text":text,"escape_chars":ja,"shell_data":
  payload,"shell_encoded":rA}
f9=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fd(byte,mode):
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
def dm(data,mode):
 return"".join(fd(byte,mode)for byte in data).encode("ascii")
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
def h6(raw,mode):
 lH=mode in f9;dist=[0]*(8 if lH else 16);ent=0;first= -1
 dollar=0;quote=0;ms=0;u_count=0;x_count=0;jf=0;nd=0
 pat=er(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ms+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lH:
    jf+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nd+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ms-u_count-x_count-jf-nd
 return(dollar,quote,ms,u_count,x_count,jf,ent,first,
  nd,tuple(dist),other)
def b5(data,mode,line_size,eol):
 raw=dm(data,mode)
 (dollar,quote,ms,u_count,x_count,jf,ent,first,nd,
  dist,other)=h6(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fd(byte,mode).encode("ascii")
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
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ms,u_count,x_count,jf,ent,first,
  nN,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nd,dist,other)
 return body,encoded_chars,stats,lines
def fc(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b5(data,alphabet_mode,line_size,eol)
def bP(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=er(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in f9:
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
 back=bytes(out);again,_c,_s,_l=b5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lG(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=fc(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,np,u_count,x_count,octal_digit_count,
  ja,iN,nN,jU,max_line_len,mean_line_len
  ,lX,n8,qT)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*np,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lX,"other_body_chars":8*qT,"line_crlfs":8*len(eol)*
  nN,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qc
  else 8*len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=bP(g7,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"octal",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",np)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iN),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lX),("digit_distribution",n8),("other_body_chars",
  qT),("body_chars",kz))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"octal_text":text,"escape_chars":ja,"octal_data":
  payload,"octal_encoded":rA}
cA=("octalesc",)
def h4(byte,mode):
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
 return"".join(h4(byte,mode)for byte in data).encode("ascii")
def gg(mode):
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
def mj(raw,mode):
 lH=mode in cA;dist=[0]*(8 if lH else 16);ent=0
 first= -1;dollar=0;quote=0;ms=0;u_count=0;x_count=0;jf=0;nd=0
 pat=gg(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ms+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lH:
    jf+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nd+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ms-u_count-x_count-jf-nd
 return(dollar,quote,ms,u_count,x_count,jf,ent,first,
  nd,tuple(dist),other)
def dj(data,mode,line_size,eol):
 raw=fa(data,mode)
 (dollar,quote,ms,u_count,x_count,jf,ent,first,nd,
  dist,other)=mj(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=h4(byte,mode).encode("ascii")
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
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ms,u_count,x_count,jf,ent,first,
  nN,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nd,dist,other)
 return body,encoded_chars,stats,lines
def h3(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dj(data,alphabet_mode,line_size,eol)
def cI(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gg(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cA:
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
 back=bytes(out);again,_c,_s,_l=dj(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pG(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=h3(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,np,u_count,x_count,octal_digit_count,
  ja,iN,nN,jU,max_line_len,mean_line_len
  ,lX,n8,qT)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*np,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lX,"other_body_chars":8*qT,"line_crlfs":8*len(eol)*
  nN,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qc
  else 8*len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=cI(g7,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"hex",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",np)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iN),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lX),("digit_distribution",n8),("other_body_chars",
  qT),("body_chars",kz))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"hex_text":text,"escape_chars":ja,"hex_data":
  payload,"hex_encoded":rA}
e1=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bt=("octalesc",)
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
def cD(data,mode):
 return"".join(en(byte,mode)for byte in data).encode("ascii")
def dd(mode):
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
def gb(raw,mode):
 ix=mode in e1;lH=mode in bt
 if ix:
  dist=[0]*2
 elif lH:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;ms=0;zero_count=0;x_count=0
 jf=0;nd=0;gO=0;pat=dd(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=el(m,mode);b_count+=token.count(98)
   ms+=token.count(92);x_count+=token.count(120)
   if ix:
    gO+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lH:
    jf+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nd+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-ms-zero_count-x_count-jf\
  -nd
 return(b_count,one_count,ms,zero_count,x_count,jf,ent,
  first,nd,tuple(dist),other,gO)
def bM(data,mode,line_size,eol):
 raw=cD(data,mode)
 (b_count,one_count,ms,zero_count,x_count,jf,ent,first,
  nd,dist,other,gO)=gb(raw,mode)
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
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,ms,zero_count,x_count,jf,ent,
  first,nN,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nd,dist,other,gO)
 return body,encoded_chars,stats,lines
def em(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bM(data,alphabet_mode,line_size,eol)
def bu(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dd(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=el(m,mode)
   if mode in e1:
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
def iw(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=em(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,np,zero_count,x_count,octal_digit_count,
  ja,iN,nN,jU,max_line_len,mean_line_len
  ,lX,n8,qT,binary_digit_count)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*np,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*lX,"other_body_chars":8*qT,
  "line_crlfs":8*len(eol)*nN,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qc else 8*len(iX),"footer_crlf":0 if
  qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=bu(g7,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"binary",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",np),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",iN),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lX),(
  "digit_distribution",n8),("other_body_chars",qT),(
  "body_chars",kz),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"binary_text":text,"escape_chars":ja,"binary_data"
  :payload,"binary_encoded":rA}
d0=("primary","boundary","check","minimal","chrprint")
bf=("primary","boundary","check","minimal","chrprint",
 "dent")
a9=("binesc",);bg=("octalesc",)
def di(byte,mode):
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
def b1(data,mode):
 return"".join(di(byte,mode)for byte in data).encode("ascii"
  )
def cF(mode):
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
def dg(m,mode):
 return m.group(1)
def e5(raw,mode):
 g1=mode in bf;ix=mode in a9
 lH=mode in bg
 if g1:
  dist=[0]*10
 elif ix:
  dist=[0]*2
 elif lH:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;ms=0;binary_digit_count=0
 x_count=0;jf=0;nd=0;pat=cF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dg(m,mode);d_count+=token.count(100)
   ms+=token.count(92);x_count+=token.count(120)
   if g1:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ix:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif lH:
    jf+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nd+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-ms-binary_digit_count-x_count\
  -jf-nd
 total_digit_count=decimal_digit_count+binary_digit_count+jf+nd
 return(d_count,decimal_digit_count,ms,binary_digit_count,x_count,
  jf,ent,first,nd,tuple(dist),other,total_digit_count)
def bv(data,mode,line_size,eol):
 raw=b1(data,mode)
 (d_count,decimal_digit_count,ms,binary_digit_count,x_count,
  jf,ent,first,nd,dist,other,total_digit_count)=e5(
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
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,ms,binary_digit_count,x_count,
  jf,ent,first,nN,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nd,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dh(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bv(data,alphabet_mode,line_size,eol)
def bm(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cF(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dg(m,mode)
   if mode in d0:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a9:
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
 back=bytes(out);again,_c,_s,_l=bv(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def g0(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=dh(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,np,binary_digit_count,x_count,
  octal_digit_count,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,
  total_digit_count)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*np,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lX,"other_body_chars":8*
  qT,"line_crlfs":8*len(eol)*nN,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qc else 8*len(iX),
  "footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=bm(g7,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"decimal",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  np),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iN),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lX),("digit_distribution",
  n8),("other_body_chars",qT),("body_chars",kz),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"decimal_text":text,"escape_chars":ja,
  "decimal_data":payload,"decimal_encoded":rA}
ea=("primary","boundary","check","minimal","chrprint")
bk=("primary","boundary","check","minimal","chrprint")
aY=("descesc","dent");bb=("binesc",)
bl=("octalesc",)
def dx(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cO(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dz(byte,mode):
 if mode=="minimal":
  return"\\t"+cO(byte)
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
  return"\\t"+dx(byte)
 return"\\t"+dx(byte)
def ca(data,mode):
 return"".join(dz(byte,mode)for byte in data).encode("ascii"
  )
def cP(mode):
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
def bW(m,mode):
 return m.group(1)
def fk(raw,mode):
 hN=mode in bk
 g1=mode in aY
 ix=mode in bb;lH=mode in bl
 if hN:
  dist=[0]*3
 elif g1:
  dist=[0]*10
 elif ix:
  dist=[0]*2
 elif lH:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;ms=0;decimal_digit_count=0
 x_count=0;jf=0;nd=0;pat=cP(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bW(m,mode)
   t_count+=token.count(116);ms+=token.count(92);x_count+=token.count(120)
   if hN:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif g1:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ix:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lH:
    jf+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nd+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-ms-decimal_digit_count\
  -x_count-jf-nd
 total_digit_count=ternary_digit_count+decimal_digit_count+jf+nd
 return(t_count,ternary_digit_count,ms,decimal_digit_count,x_count
  ,jf,ent,first,nd,tuple(dist),other,total_digit_count)
def bD(data,mode,line_size,eol):
 raw=ca(data,mode)
 (t_count,ternary_digit_count,ms,decimal_digit_count,x_count,
  jf,ent,first,nd,dist,other,total_digit_count)=fk(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dz(byte,mode).encode("ascii")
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
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,ms,decimal_digit_count,x_count
  ,jf,ent,first,nN,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nd,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dy(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bD(data,alphabet_mode,line_size,eol)
def br(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cP(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bW(m,mode)
   if mode in ea:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bb:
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
 back=bytes(out);again,_c,_s,_l=bD(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hM(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=dy(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,np,decimal_digit_count,x_count,
  octal_digit_count,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,
  total_digit_count)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*np,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lX,"other_body_chars":8*
  qT,"line_crlfs":8*len(eol)*nN,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qc else 8*len(iX),
  "footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=br(g7,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"ternary",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  np),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iN),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lX),("digit_distribution",
  n8),("other_body_chars",qT),("body_chars",kz),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"ternary_text":text,"escape_chars":ja,
  "ternary_data":payload,"ternary_encoded":rA}
b0=("primary","boundary","check","minimal","chrprint")
aR=("primary","boundary","check","minimal",
 "chrprint")
aL=("ternesc",);aK=("descesc","dent")
aP=("binesc",);aS=("octalesc",)
def bQ(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bA(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aF(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bS(byte,mode):
 if mode=="minimal":
  return"\\q"+bA(byte)
 if mode=="ternesc":
  return"\\t"+aF(byte)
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
  return"\\q"+bQ(byte)
 return"\\q"+bQ(byte)
def bp(data,mode):
 return"".join(bS(byte,mode)for byte in data).encode(
  "ascii")
def bB(mode):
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
def be(m,mode):
 return m.group(1)
def cL(raw,mode):
 dU=mode in aR
 hN=mode in aL
 g1=mode in aK
 ix=mode in aP
 lH=mode in aS
 if dU:
  dist=[0]*4
 elif hN:
  dist=[0]*3
 elif g1:
  dist=[0]*10
 elif ix:
  dist=[0]*2
 elif lH:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;ms=0;ternary_digit_count=0
 x_count=0;jf=0;nd=0;pat=bB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=be(m,mode)
   q_count+=token.count(113);ms+=token.count(92);x_count+=token.count(120)
   if dU:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hN:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif g1:
    for c in digits:
     dist[c-48]+=1
   elif ix:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lH:
    jf+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nd+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-ms-ternary_digit_count\
  -x_count-jf-nd
 total_digit_count=quaternary_digit_count+ternary_digit_count+jf\
  +nd
 return(q_count,quaternary_digit_count,ms,ternary_digit_count,
  x_count,jf,ent,first,nd,tuple(dist),other,
  total_digit_count)
def a8(data,mode,line_size,eol):
 raw=bp(data,mode)
 (q_count,quaternary_digit_count,ms,ternary_digit_count,x_count,
  jf,ent,first,nd,dist,other,total_digit_count)=cL(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bS(byte,mode).encode("ascii")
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
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,ms,ternary_digit_count,
  x_count,jf,ent,first,nN,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nd,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a8(data,alphabet_mode,line_size,eol)
def aU(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bB(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=be(m,mode)
   if mode in b0:
    value=int(digits,4)
   elif mode in aL:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aP:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aS:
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
 back=bytes(out);again,_c,_s,_l=a8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dT(seq,line_size=64,alphabet_mode="primary",hx
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=bR(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,np,ternary_digit_count,x_count,
  octal_digit_count,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,
  total_digit_count)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*np,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lX,
  "other_body_chars":8*qT,"line_crlfs":8*len(eol)*nN,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qc else 8*
  len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=aU(g7,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"quaternary",data_mode,n,8*len(i3),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  np),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iN),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lX),("digit_distribution",
  n8),("other_body_chars",qT),("body_chars",kz),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"quaternary_text":text,"escape_chars":ja,
  "quaternary_data":payload,"quaternary_encoded":rA}
d8=("primary","boundary","check","minimal","chrprint")
bh=("primary","boundary","check","minimal","chrprint")
aM=("quatesc",);aX=("ternesc",)
aW=("descesc","dent");ba=("binesc",)
bj=("octalesc",)
def dp(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cM(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aG(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aV(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dr(byte,mode):
 if mode=="minimal":
  return"\\5"+cM(byte)
 if mode=="quatesc":
  return"\\q"+aG(byte)
 if mode=="ternesc":
  return"\\t"+aV(byte)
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
  return"\\5"+dp(byte)
 return"\\5"+dp(byte)
def b7(data,mode):
 return"".join(dr(byte,mode)for byte in data).encode("ascii"
  )
def cN(mode):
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
def bT(m,mode):
 return m.group(1)
def fe(raw,mode):
 hC=mode in bh
 dU=mode in aM
 hN=mode in aX
 g1=mode in aW
 ix=mode in ba;lH=mode in bj
 if hC:
  dist=[0]*5
 elif dU:
  dist=[0]*4
 elif hN:
  dist=[0]*3
 elif g1:
  dist=[0]*10
 elif ix:
  dist=[0]*2
 elif lH:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;ms=0
 quaternary_digit_count=0;x_count=0;jf=0;nd=0
 pat=cN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bT(m,mode)
   if hC:
    five_count+=token.count(53)
   ms+=token.count(92);x_count+=token.count(120)
   if hC:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif dU:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hN:
    for c in digits:
     dist[c-48]+=1
   elif g1:
    for c in digits:
     dist[c-48]+=1
   elif ix:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lH:
    jf+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nd+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-ms-quaternary_digit_count\
  -x_count-jf-nd
 total_digit_count=senary_digit_count+quaternary_digit_count+jf+nd
 return(five_count,senary_digit_count,ms,quaternary_digit_count,
  x_count,jf,ent,first,nd,tuple(dist),other,
  total_digit_count)
def bC(data,mode,line_size,eol):
 raw=b7(data,mode)
 (five_count,senary_digit_count,ms,quaternary_digit_count,x_count,
  jf,ent,first,nd,dist,other,total_digit_count)=fe(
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
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,ms,quaternary_digit_count,
  x_count,jf,ent,first,nN,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nd,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dq(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bC(data,alphabet_mode,line_size,eol)
def bq(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cN(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bT(m,mode)
   if mode in d8:
    value=int(digits,5)
   elif mode in aM:
    value=int(digits,4)
   elif mode in aX:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in ba:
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
 back=bytes(out);again,_c,_s,_l=bC(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hB(seq,line_size=64,alphabet_mode="primary",hx=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=dq(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,np,quaternary_digit_count,x_count,
  octal_digit_count,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,
  total_digit_count)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*np,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lX,
  "other_body_chars":8*qT,"line_crlfs":8*len(eol)*nN,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qc else 8*
  len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=bq(g7,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"quinary",data_mode,n,8*len(i3),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",np),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iN),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lX),("digit_distribution",n8),("other_body_chars",
  qT),("body_chars",kz),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"quinary_text":text,"escape_chars":ja,
  "quinary_data":payload,"quinary_encoded":rA}
bK=("primary","boundary","check","minimal","chrprint")
aN=("primary","boundary","check","minimal",
 "chrprint")
ak=("octaesc",)
ad=("heptaesc",)
aj=("hexaesc",)
ae=("pentaesc",)
af=("tetraesc",);at=("triesc",)
aq=("duoesc",);ax=("unesc",)
aI=("nonesc",);aw=("octesc",)
ar=("septesc",);aJ=("senesc",)
aB=("quinesc",);al=("quatesc",)
aC=("ternesc",);aA=("descesc","dent")
aH=("binesc",);aO=("octalesc",)
def bw(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def bn(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def ah(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def ab(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def ap(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def am(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aD(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def au(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def ao(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aE(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def ay(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def az(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def by(byte,mode):
 if mode=="minimal":
  return"\\n"+bn(byte)
 if mode=="octaesc":
  return"\\o"+ah(byte)
 if mode=="heptaesc":
  return"\\e"+aa(byte)
 if mode=="hexaesc":
  return"\\h"+ag(byte)
 if mode=="pentaesc":
  return"\\p"+ab(byte)
 if mode=="tetraesc":
  return"\\q"+ac(byte)
 if mode=="triesc":
  return"\\t"+ap(byte)
 if mode=="duoesc":
  return"\\d"+am(byte)
 if mode=="unesc":
  return"\\u"+av(byte)
 if mode=="nonesc":
  return"\\9"+aD(byte)
 if mode=="octesc":
  return"\\8"+au(byte)
 if mode=="septesc":
  return"\\7"+ao(byte)
 if mode=="senesc":
  return"\\6"+aE(byte)
 if mode=="quinesc":
  return"\\5"+ay(byte)
 if mode=="quatesc":
  return"\\q"+ai(byte)
 if mode=="ternesc":
  return"\\t"+az(byte)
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
  return"\\n"+bw(byte)
 return"\\n"+bw(byte)
def bc(data,mode):
 return"".join(by(byte,mode)for byte in data).encode(
  "ascii")
def bo(mode):
 if mode=="minimal":
  return re.compile(rb"\\n(0|[1-9ABCDEFGHI][0-9ABCDEFGHI]{0,1})")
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
 return re.compile(rb"\\n([0-9ABCDEFGHI]{2})")
def a7(m,mode):
 return m.group(1)
def b2(raw,mode):
 cU=mode in aN
 dQ=mode in ak
 cW=mode in ad
 dO=mode in aj
 c5=mode in ae
 c8=mode in af
 eV=mode in at
 eH=mode in aq
 f2=mode in ax
 je=mode in aI
 fN=mode in aw
 eS=mode in ar
 jr=mode in aJ
 hC=mode in aB
 dU=mode in al
 hN=mode in aC
 g1=mode in aA
 ix=mode in aH
 lH=mode in aO
 if cU:
  dist=[0]*19
 elif dQ:
  dist=[0]*18
 elif cW:
  dist=[0]*17
 elif dO:
  dist=[0]*16
 elif c5:
  dist=[0]*15
 elif c8:
  dist=[0]*14
 elif eV:
  dist=[0]*13
 elif eH:
  dist=[0]*12
 elif f2:
  dist=[0]*11
 elif je:
  dist=[0]*9
 elif fN:
  dist=[0]*8
 elif eS:
  dist=[0]*7
 elif jr:
  dist=[0]*6
 elif hC:
  dist=[0]*5
 elif dU:
  dist=[0]*4
 elif hN:
  dist=[0]*3
 elif g1:
  dist=[0]*10
 elif ix:
  dist=[0]*2
 elif lH:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;n_count=0;enneadecary_digit_count=0;ms=0
 octodecary_digit_count=0;x_count=0;jf=0;nd=0
 pat=bo(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a7(m,mode)
   if cU:
    n_count+=token.count(110)
   ms+=token.count(92);x_count+=token.count(120)
   if cU:
    enneadecary_digit_count+=len(digits)
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dQ:
    octodecary_digit_count+=len(digits)
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif cW:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dO:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif c5:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif c8:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif eV:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eH:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif f2:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif je:
    for c in digits:
     dist[c-48]+=1
   elif fN:
    for c in digits:
     dist[c-48]+=1
   elif eS:
    for c in digits:
     dist[c-48]+=1
   elif jr:
    for c in digits:
     dist[c-48]+=1
   elif hC:
    for c in digits:
     dist[c-48]+=1
   elif dU:
    for c in digits:
     dist[c-48]+=1
   elif hN:
    for c in digits:
     dist[c-48]+=1
   elif g1:
    for c in digits:
     dist[c-48]+=1
   elif ix:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lH:
    jf+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nd+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-n_count-enneadecary_digit_count-ms-octodecary_digit_count\
  -x_count-jf-nd
 total_digit_count=enneadecary_digit_count+octodecary_digit_count+jf\
  +nd
 return(n_count,enneadecary_digit_count,ms,octodecary_digit_count,
  x_count,jf,ent,first,nd,tuple(dist),other,
  total_digit_count)
def aT(data,mode,line_size,eol):
 raw=bc(data,mode)
 (n_count,enneadecary_digit_count,ms,octodecary_digit_count,
  x_count,jf,ent,first,nd,dist,other,total_digit_count)=b2(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=by(byte,mode).encode("ascii")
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
 nN=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n_count,enneadecary_digit_count,ms,octodecary_digit_count,
  x_count,jf,ent,first,nN,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nd,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bx(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aT(data,alphabet_mode,line_size,eol)
def aQ(body,mode,line_size,eol,nn):
 if not body:
  return b""if not nn else None
 pe=[];pos=0
 for idx,ln in enumerate(nn):
  rn=body[pos:pos+ln]
  if len(rn)!=ln:
   return None
  pos+=ln;pe.append(rn)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pe:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pe)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bo(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a7(m,mode)
   if mode in bK:
    value=int(digits,19)
   elif mode in ak:
    value=int(digits,18)
   elif mode in ad:
    value=int(digits,17)
   elif mode in aj:
    value=int(digits,16)
   elif mode in ae:
    value=int(digits,15)
   elif mode in af:
    value=int(digits,14)
   elif mode in at:
    value=int(digits,13)
   elif mode in aq:
    value=int(digits,12)
   elif mode in ax:
    value=int(digits,11)
   elif mode in aI:
    value=int(digits,9)
   elif mode in aw:
    value=int(digits,8)
   elif mode in ar:
    value=int(digits,7)
   elif mode in aJ:
    value=int(digits,6)
   elif mode in aB:
    value=int(digits,5)
   elif mode in al:
    value=int(digits,4)
   elif mode in aC:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aH:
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
 back=bytes(out);again,_c,_s,_l=aT(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def cT(seq,line_size=64,alphabet_mode="primary",
 hx="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gq(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mB(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ob=(data_bits+7)//8;data_bytes=dict_bytes+ob
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ob*8-data_bits)).to_bytes(ob,"big")if ob else b""
  else:
   sym=bytes(ob)
  payload=dictionary+sym;byte_pad=ob*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  i4=(f"-----begin {member_name}-----")
  iX=(f"-----end {member_name}-----")
 else:
  i4=(f"-----BEGIN {member_name}-----")
  iX=(f"-----END {member_name}-----")
 i3=i4.encode()+eol;iW=iX.encode()+eol
 rA,kz,stats,lines=bx(payload,alphabet_mode
  ,line_size,eol)
 (n_count,enneadecary_digit_count,np,octodecary_digit_count,
  x_count,octal_digit_count,ja,iN,nN,jU,
  max_line_len,mean_line_len,lX,n8,qT,
  total_digit_count)=stats
 nL=len(lines)
 qc=container_mode in("no_header_footer","header_footer_excluded")
 kU=b""if qc else i3
 kV=b""if qc else iW;body=rA+(eol if lines else b"")
 text=kU+body+kV
 split={"header":0 if qc else 8*len(i4),"header_crlf":0 if
  qc else 8*len(eol),"n_chars":8*n_count,"enneadecary_digit_chars":
  8*enneadecary_digit_count,"backslash_chars":8*np,
  "octodecary_digit_chars":8*octodecary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lX,
  "other_body_chars":8*qT,"line_crlfs":8*len(eol)*nN,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qc else 8*
  len(iX),"footer_crlf":0 if qc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hz=data_bits;i2=total-hz;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qc:
   if not raw.startswith(i3):
    ok=False
   raw=raw[len(i3):]
   if not raw.endswith(iW):
    ok=False
   raw=raw[:len(raw)-len(iW)]if iW else raw
  g7=raw
  if g7!=body:
   ok=False
  hy=aQ(g7,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hy is None:
   ok=False;hy=b""
  kI=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hy)!=kI:
   ok=False
  if alphabet_mode=="check":
   if len(hy)<4:
    ok=False;hy=b""
   else:
    body,chk=(hy[:-4],hy[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hy=body
  if hy!=payload:
   ok=False
  if len(hy)!=data_bytes:
   ok=False
  fork=hy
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
 elements=[];element_bases=[];ky=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ky+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ky))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+i2/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+i2\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nQ=((0,n,"enneadecary",data_mode,n,8*len(i3),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(i4,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nL,len(i3),kz,nN,byte_pad,len
  (text),kz,nL,ja,len(iW),len(
  iW),len(text),line_size,data_mode,len(i3),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(i4.encode()),tuple(iX.
  encode()),tuple(b"-----END"))
 fields=(("header",len(i3)),("data_bytes",data_bytes),("lines",
  nL),("encoded_chars",kz),("line_breaks",nN),(
  "escape_count",ja),("text_bytes",len(text)),("n_count",n_count
  ),("enneadecary_digit_count",enneadecary_digit_count),(
  "backslase_count",np),("octodecary_digit_count",
  octodecary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iN),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lX),("digit_distribution",n8),("other_body_chars",
  qT),("body_chars",kz),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":i2,"preamble":i2,
  "payload":hz,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nQ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nN,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":i2,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nN,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nN,"archive_pad_bytes":nN,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nL,kz,nN,kz),
  "trailer_hex":(tuple(iW),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(i3),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(i3),"main_block":len
  (i3),"file_block":len(i3),"archive_block_bytes":len(
  i3)+len(iW),"dir_offset":len(i3),
  "dir_length":nL,"offsets":(len(i3),),"header_bytes":
  i3,"enneadecary_text":text,"escape_chars":ja,
  "enneadecary_data":payload,"enneadecary_encoded":rA}
def bH(ids):
 key=tuple(ids)
 if key in d7:
  return d7[key]
 result=an(list(ids));d7[key]=result
 return result
def an(ids):
 freq=iY(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=c6(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cT(ids)
 c4=float(cT(ids,alphabet_mode="octaesc")[
  "total"])
 cu=float(cT(ids,alphabet_mode="heptaesc")[
  "total"])
 cX=float(cT(ids,alphabet_mode="hexaesc")[
  "total"])
 cw=float(cT(ids,alphabet_mode="pentaesc")[
  "total"])
 cy=float(cT(ids,alphabet_mode="tetraesc")[
  "total"])
 dW=float(cT(ids,alphabet_mode="triesc")[
  "total"])
 dI=float(cT(ids,alphabet_mode="duoesc")[
  "total"])
 eZ=float(cT(ids,alphabet_mode="unesc")["total"
  ])
 ht=float(cT(ids,alphabet_mode="nonesc")["total"]
  )
 eM=float(cT(ids,alphabet_mode="octesc")[
  "total"])
 dV=float(cT(ids,alphabet_mode="septesc")[
  "total"])
 hE=float(cT(ids,alphabet_mode="senesc")["total"]
  )
 fQ=float(hB(ids)["total"])
 c7=float(dT(ids)["total"])
 fY=float(hM(ids)["total"])
 fq=float(g0(ids)["total"])
 gP=float(iw(ids)["total"])
 ne=float(pG(ids)["total"]);jg=float(lG(ids)["total"])
 jx=float(lS(ids)["total"])
 jk=float(lN(ids)["total"]);pL=float(rO(ids)["total"])
 mL=float(pk(ids)["total"]);k3=float(nc(ids)["total"])
 l0=float(oj(ids)["total"]);l6=float(om(ids)["total"])
 lL=float(nT(ids)["total"]);nP=float(qo(ids)["total"])
 qu=float(sj(ids)["total"]);gM=float(it(ids)["total"])
 ot=float(q3(ids)["total"])
 gH=float(im(ids)["total"])
 gJ=float(ip(ids)["total"])
 gI=float(io(ids)["total"])
 gL=float(ir(ids)["total"])
 gF=float(ik(ids)["total"])
 gG=float(il(ids)["total"])
 gK=float(iq(ids)["total"])
 ma=float(os(ids)["total"]);oq=float(q1(ids)["total"])
 on=float(qY(ids)["total"]);ng=float(pI(ids)["total"])
 nf=float(pH(ids)["total"]);m9=float(pE(ids)["total"])
 oo=float(qZ(ids)["total"]);nO=float(qn(ids)["total"])
 oy=float(q5(ids)["total"]);mq=float(o2(ids)["total"])
 nm=float(pR(ids)["total"]);mr=float(o3(ids)["total"])
 mA=float(o9(ids)["total"]);nX=float(qv(ids)["total"])
 o1=float(rf(ids)["total"]);kx=float(mK(ids)["total"])
 oe=float(qS(ids)["total"])
 hF=float(jv(ids)["total"])
 ow=float(q4(ids)["total"]);mb=float(ox(ids)["total"])
 kX=float(na(ids)["total"]);q2=float(sR(ids)["total"])
 iC=float(kg(ids)["total"]);nC=float(p5(ids)["total"])
 ez=float(fm(ids,0.5)[0])if n else 0.0
 jc=float(lm(ids)["total"])
 lq=float(nA(ids)["total"]);lj=float(nx(ids)["total"])
 nw=float(p1(ids)["total"]);lk=float(ny(ids)["total"])
 nz=float(p3(ids)["total"])
 hI=float(jA(ids)["total"])
 nu=float(pX(ids)["total"]);mc=float(oz(ids)["total"])
 gR=float(iB(ids)["total"])
 fr=float(g2(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];ry=kC(ids)
 pm_c=se(ids);gol=i0(ids);rans_c=nW(ids);tans_c=od(ids)
 nl,_,_=he(freq)
 k4=float(sum(f*nl[x]for x,f in freq.items()))
 fV=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 rP=n*h_bits;_,pZ=rT(ids);bwt=o8(ids);ppm=qr(ids)
 ctw=pl(ids);rep=eQ(ids);dmc=pr(ids)
 lr=float(nB(ids)["total"])
 hv=[("enneadecary",b_lz),("octodecary",c4),(
  "heptadecary",cu),("hexadecary",cX),(
  "pentadecary",cw),("tetradecary",cy),(
  "tridecary",dW),("duodecary",dI),("undecary",
  eZ),("nonary",ht),("octonary",eM),(
  "septenary",dV),("senary",hE),("quinary",
  fQ),("quaternary",c7),("ternary",fY
  ),("decimal",fq),("binary",gP),("hex",ne),(
  "octal",jg),("shell",jx),("regex",jk),("js",
  pL),("css",mL),("hent",k3),("uesc",l0),(
  "utf7",l6),("puny",lL),("pct",nP),("qp",qu
  ),("base91",gM),("z85",ot),("base45",gH),(
  "base62",gJ),("base58",gI),("base85",gL),
  ("base16",gF),("base32",gG),("base64",gK)
  ,("yenc",ma),("xxe",oq),("uue",on),("hqx",
  ng),("hog",nf),("grp",m9),("wad",oo),("pak"
  ,nO),("zoo",oy),("arc",mq),("lha",nm),(
  "arj",mr),("cab",mA),("rar",nX),("ar",o1),(
  "cpio",kx),("tar",oe),("7z",hF),("zip",
  ow),("zlib",mb),("gzip",kX),("xz",q2),(
  "bzip2",iC),("lzx",nC),("lznt1",jc),("lzrw",
  lq),("lzjb",lj),("lzf",nw),("lzma",lk),(
  "lzo",nz),("snappy",hI),("lz4",nu),("zstd",
  mc),("brotli",gR),("deflate",fr),("lzss",
  lr),("lzw",float(p4(ids)["total"])),("lz77",lr),(
  "adaptive_huffman",float(fn(ids))),("elias_delta",float(
  ry["totals"]["delta"])),("elias_gamma",float(ry["totals"][
  "gamma"])),("elias_omega",float(ry["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",k4),("shannon_length",fV),("fixed_length",
  float(n*mB(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",rP),("arithmetic_terminated",rP+2 if n
  else 0.0),("adaptive_arithmetic",ez),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",pZ)]
 iF=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hv)
 elems=core["elements"];counts=core["counts"];nr=counts.get("literal",0)
 rep_n=0;kJ=0;sE=nr;hm=core["archive_blocks"]
 eX=core["extra_n"];rk=core["chunks"]
 def oa(vals):
  return(r12(r1(vals)),r12(nH(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sf(vals)))
 def mP(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kp(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];pT=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 rR=sorted(pT,key=lambda r:(-r[1],repr(r[0])))[:10]
 ld=sorted(pT,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mB(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 lU=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "n_chars",split["n_chars"]),("enneadecary_digit_chars",split[
  "enneadecary_digit_chars"]),("backslash_chars",split["backslash_chars"]
  ),("octodecary_digit_chars",split["octodecary_digit_chars"]),("x_chars"
  ,split["x_chars"]),("octal_digit_chars",split["octal_digit_chars"]),(
  "hex_digit_chars",split["hex_digit_chars"]),("other_body_chars",split[
  "other_body_chars"]),("line_crlfs",split["line_crlfs"]),("final_crlf",
  split["final_crlf"]),("footer",split["footer"]),("footer_crlf",split[
  "footer_crlf"]),))
 sx=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];iD=[e[6]for e in elems]
 fP=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-rP),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),sE,nr,rep_n,kJ,rk,
  hm,eX,n,r12(ratio(sE,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kJ,sE)),oa(ml_vals),oa(of_vals)
  ,oa(iD),mP(ml_vals),mP(of_vals),mP
  (core["rep_slots"]),mP([e[2]for e in elems]),lU,(core[
  "wlit"],core["chunk_size"],core["window"]),(rk,hm,
  eX),(sE,rk,n),tuple(rR),tuple(ld),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sx,kp((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kp((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rk,rk),("header_block",hm,rk),(
  "extra_block",eX,rk),("token",sE,sE),(
  "literal",nr,sE),("rep_match",rep_n,sE),(
  "explicit_match",kJ,sE),("match",rep_n+kJ,sE)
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
 jD=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 ji,prev=[],None
 for k in ks:
  pc=cT(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   ru=(0.0,)*6
  else:
   ru=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  ji.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+ru);prev=vals
 cl=(fP,iF,jD,tuple(
  ji))
 primary=per_token
 def jE(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cT(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kh(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 hO=[jE("line_76",line_size=76),jE("line_72",
  line_size=72),jE("no_wrapping",line_size=0),jE(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jE
  ("minimal_enneadecary",alphabet_mode="minimal"),jE(
  "octodecary_escape",alphabet_mode="octaesc"),jE(
  "heptadecary_escape",alphabet_mode="heptaesc"),jE(
  "hexadecary_escape",alphabet_mode="hexaesc"),jE(
  "pentadecary_escape",alphabet_mode="pentaesc"),jE(
  "tetradecary_escape",alphabet_mode="tetraesc"),jE(
  "tridecary_escape",alphabet_mode="triesc"),jE(
  "duodecary_escape",alphabet_mode="duoesc"),jE(
  "undecary_escape",alphabet_mode="unesc"),jE("nonary_escape",
  alphabet_mode="nonesc"),jE("octonary_escape",alphabet_mode=
  "octesc"),jE("septenary_escape",alphabet_mode="septesc"),
  jE("senary_escape",alphabet_mode="senesc"),jE(
  "quinary_escape",alphabet_mode="quinesc"),jE(
  "quaternary_escape",alphabet_mode="quatesc"),jE(
  "ternary_escape",alphabet_mode="ternesc"),jE("decimal_escape",
  alphabet_mode="descesc"),jE("decimal_entity",alphabet_mode=
  "dent"),jE("binary_escape",alphabet_mode="binesc"),jE
  ("hex_escape",alphabet_mode="hexesc"),jE("octal_escape",
  alphabet_mode="octalesc"),jE("shell_escape",alphabet_mode=
  "shellesc"),jE("regex_escape",alphabet_mode="regexesc"),
  jE("js_escape",alphabet_mode="jsesc"),jE("css_escape"
  ,alphabet_mode="cssesc"),jE("html_entity",alphabet_mode="hent"
  ),jE("chr_printable",alphabet_mode="chrprint"),jE(
  "checksum_double_sha256",alphabet_mode="check"),jE("lf",
  line_mode="lf"),jE("longer_label",label_mode="longer"),
  jE("no_header_footer",container_mode="no_header_footer"),
  jE("header_footer_excluded",container_mode=
  "header_footer_excluded"),jE("crlfs_excluded",container_mode=
  "crlfs_excluded"),jE("container_excluded",container_mode=
  "data_only"),jE("data_8bit",data_mode="byte8"),jE(
  "data_utf8_newline",data_mode="utf8"),jE("data_dictionary",
  data_mode="dictionary"),jE("reversed",list(reversed(ids))),
  jE("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jE("hapax_removed",[x for x in ids if x not in hapax]),
  jE("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  hO.append(jE(f"cap_{cap_k}_overflow",kh(
   cap_k)))
 half=n//2
 r9=[jE("first_half",ids[:half]),jE("second_half",
  ids[half:]),jE("even_positions",ids[1::2]),jE(
  "odd_positions",ids[0::2])]
 if hapax:
  mS=gq(hapax)[0];pt=[x for x in ids if x!=mS]
 else:
  pt=list(ids)
 rw=[]
 for x in ids:
  rw.append(x)
  if x in hapax:
   rw.append(x)
 jt=[jE("drop_one_hapax_type",pt),jE(
  "duplicate_hapax",rw)]
 variants=(tuple(hO),tuple(r9),tuple(jt))
 sgt=sz(freq)if n else{"h":0.0,"p0":0.0}
 qL=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=lP(freq)[0];katz_h=hf(freq)[0];jm_h=kF(jm_qs(freqs))
 kn_h,mkn_h,_=k9(freq);wb_h,op,_=l8(freq)
 rC,qD,sd_b=dD(ids);huff_l=ratio(k4,n)
 n5=ratio(fV,n);rF=float(mB(v))if v>1 else 0.0
 ie=(fm(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(pZ,n)
 lz_c=len(li(ids)["phrases"]);rV=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sg=ratio(sum(ppm["escape_counts"].values()),n)
 rC=[("enneadecary",ratio(b_lz,n)*ln2),("octodecary",ratio(
  c4,n)*ln2),("heptadecary",ratio(cu,n)*ln2)
  ,("hexadecary",ratio(cX,n)*ln2),("pentadecary",ratio(
  cw,n)*ln2),("tetradecary",ratio(cy,n)*ln2
  ),("tridecary",ratio(dW,n)*ln2),("duodecary",ratio(
  dI,n)*ln2),("undecary",ratio(eZ,n)*ln2),(
  "nonary",ratio(ht,n)*ln2),("octonary",ratio(eM,n)
  *ln2),("septenary",ratio(dV,n)*ln2),("senary",ratio(
  hE,n)*ln2),("quinary",ratio(fQ,n)*ln2),(
  "quaternary",ratio(c7,n)*ln2),("ternary",ratio(
  fY,n)*ln2),("decimal",ratio(fq,n)*ln2),("binary",
  ratio(gP,n)*ln2),("hex",ratio(ne,n)*ln2),("octal",
  ratio(jg,n)*ln2),("shell",ratio(jx,n)*ln2),("regex",
  ratio(jk,n)*ln2),("js",ratio(pL,n)*ln2),("css",ratio(
  mL,n)*ln2),("hent",ratio(k3,n)*ln2),("uesc",ratio(
  l0,n)*ln2),("utf7",ratio(l6,n)*ln2),("puny",ratio(
  lL,n)*ln2),("pct",ratio(nP,n)*ln2),("qp",ratio(qu,
  n)*ln2),("base91",ratio(gM,n)*ln2),("z85",ratio(ot,n)*
  ln2),("base45",ratio(gH,n)*ln2),("base62",ratio(gJ,
  n)*ln2),("base58",ratio(gI,n)*ln2),("base85",ratio(
  gL,n)*ln2),("base16",ratio(gF,n)*ln2),("base32",
  ratio(gG,n)*ln2),("base64",ratio(gK,n)*ln2),("yenc"
  ,ratio(ma,n)*ln2),("xxe",ratio(oq,n)*ln2),("uue",ratio(
  on,n)*ln2),("hqx",ratio(ng,n)*ln2),("hog",ratio(nf
  ,n)*ln2),("grp",ratio(m9,n)*ln2),("wad",ratio(oo,n)*ln2),
  ("pak",ratio(nO,n)*ln2),("zoo",ratio(oy,n)*ln2),("arc",
  ratio(mq,n)*ln2),("lha",ratio(nm,n)*ln2),("arj",ratio(
  mr,n)*ln2),("cab",ratio(mA,n)*ln2),("rar",ratio(nX
  ,n)*ln2),("ar",ratio(o1,n)*ln2),("cpio",ratio(kx,n)*ln2),
  ("tar",ratio(oe,n)*ln2),("7z",ratio(hF,n)*ln2),("zip",
  ratio(ow,n)*ln2),("zlib",ratio(mb,n)*ln2),("gzip",ratio(
  kX,n)*ln2),("xz",ratio(q2,n)*ln2),("bzip2",ratio(
  iC,n)*ln2),("lzx",ratio(nC,n)*ln2),("lznt1",ratio(
  jc,n)*ln2),("lzrw",ratio(lq,n)*ln2),("lzjb",ratio(
  lj,n)*ln2),("lzf",ratio(nw,n)*ln2),("lzma",ratio(
  lk,n)*ln2),("lzo",ratio(nz,n)*ln2),("snappy",ratio(
  hI,n)*ln2),("lz4",ratio(nu,n)*ln2),("zstd",ratio(
  mc,n)*ln2),("brotli",ratio(gR,n)*ln2),("deflate",
  ratio(fr,n)*ln2),("lzss",ratio(lr,n)*ln2),("lzw",
  ratio(p4(ids)["total"],n)*ln2),("lz77",ratio(lr,n)*ln2),(
  "adaptive_huffman",ratio(fn(ids),n)*ln2),("elias_delta",
  ratio(ry["totals"]["delta"],n)*ln2),("elias_gamma",ratio(ry[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(ry["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sg),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",rV),(
  "huffman",huff_l*ln2),("shannon_length",n5*ln2),("fixed_length",
  rF*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(rP+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  ie*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qL),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  op),("perks",g3(freqs,ratio(1,v))[0]),("laplace",
  g3(freqs,1.0)[0]),("jeffreys",g3(freqs,0.5)[0]),(
  "wolpert_wolf",g3(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",r7(freqs)["primary"])]+rC
 lM={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sy=sd_b/ln2;entropy_comp=[]
 for label,val in rC:
  val_b=val if label in lM else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sy)),r12(ratio(val_b-per_token,sy))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qD]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pm=mM=rq=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pm+=ratio(count,v)
  mM+=ratio(k*count,n)
  m7=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rq+=m7
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  pY=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=pY
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pm),r12(mM),r12(m7),r12(rq),r12(pY),r12
   (cum_lz),r12(r1([occ_lengths[i]for i in idx])),r12(r1([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rq+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(r1([occ_lengths[i
  ]for i in gt_idx])),r12(r1([first_pos[x]for x in gt]))))
 mJ=(h_bits,per_token)
 g4=gq(x for x,f in freq.items()if f>=3);per_id=[]
 sl,sk={},{}
 for ident in g4:
  f=freq[ident];p=ratio(f,n);n3= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sb=list(ids);sb.remove(ident)
  qW=[x for x in ids if x!=ident]
  def leave(seq):
   qJ=iY(seq)
   hb=(c6(qJ)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cT(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mJ):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qh=leave(sb);typ,qV=leave(qW)
  sl[ident]=qV[1]-mJ[1];sk[ident]=qh[1]-mJ[1]
  kb=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(n3),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kb),r12(ratio(kb,b_lz)))+occ+typ)
 if g4:
  mt=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rg=[gq(x for x in g4 if test(sl[x]))for
   test in mt]
  mV=sorted(g4,key=lambda x:(-freq[x],repr(x)))
  pu=sorted(g4,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sl[x]),r12(sk[x])
    )
  eligible=(len(g4),stats4([sl[x]for x in g4]),
   stats4([sk[x]for x in g4]),[(len(bd),bd)for bd in
   rg],[entry(x)for x in mV[:10]],[entry(x)for x in pu[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nH(vals)),r12(sf(vals))]
  bands={"above_mean":gq(x for x,f in freq.items()if f*v>n),
   "at_mean":gq(x for x,f in freq.items()if f*v==n),
   "below_mean":gq(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"enneadecary":cl,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def lZ(ids):
 freq=iY(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def mQ():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def iJ():
 out=[]
 for text in mQ():
  out+=re.findall(r"analyze_results identifier-enneadecary-escape",text,
   flags=re.IGNORECASE)
 return out
def dH():
 return sum(len(re.findall(r"identifier-enneadecary-escape",t,flags=re.
  IGNORECASE))for t in mQ())
def test_analyze_results_identifier_enneadecary_escape_total():
 ids=cv();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_enneadecary_escape_maximum():
 ids=cv()
 assert max(iY(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gE(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_enneadecary_escape_minimum():
 ids=cv()
 assert min(iY(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gE(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_enneadecary_escape_plugin():
 si=bH(cv())
 assert si["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_enneadecary_escape_primary():
 si=bH(cv())
 assert si["enneadecary"]==EXPECTED_ENNEADECARY
 assert si["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_ENNEADECARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","n_chars",
  "enneadecary_digit_chars","backslash_chars","octodecary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==19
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_ENNEADECARY[1])==98
 assert EXPECTED_ENNEADECARY[1][0][0]=="enneadecary"
 assert EXPECTED_ENNEADECARY[1][1][0]=="octodecary"
 assert EXPECTED_ENNEADECARY[1][2][0]=="heptadecary"
 assert EXPECTED_ENNEADECARY[1][3][0]=="hexadecary"
 assert EXPECTED_ENNEADECARY[1][4][0]=="pentadecary"
 assert EXPECTED_ENNEADECARY[1][5][0]=="tetradecary"
 assert EXPECTED_ENNEADECARY[1][6][0]=="tridecary"
 assert EXPECTED_ENNEADECARY[1][7][0]=="duodecary"
 assert EXPECTED_ENNEADECARY[1][8][0]=="undecary"
 assert EXPECTED_ENNEADECARY[1][9][0]=="nonary"
 assert EXPECTED_ENNEADECARY[1][10][0]=="octonary"
 assert EXPECTED_ENNEADECARY[1][11][0]=="septenary"
 assert EXPECTED_ENNEADECARY[1][12][0]=="senary"
 assert EXPECTED_ENNEADECARY[1][13][0]=="quinary"
 assert EXPECTED_ENNEADECARY[1][14][0]=="quaternary"
 assert EXPECTED_ENNEADECARY[1][15][0]=="ternary"
 assert EXPECTED_ENNEADECARY[1][16][0]=="decimal"
 assert EXPECTED_ENNEADECARY[1][17][0]=="binary"
 assert EXPECTED_ENNEADECARY[1][18][0]=="hex"
 assert EXPECTED_ENNEADECARY[1][19][0]=="octal"
 assert EXPECTED_ENNEADECARY[1][20][0]=="shell"
 assert EXPECTED_ENNEADECARY[1][21][0]=="regex"
 assert EXPECTED_ENNEADECARY[1][22][0]=="js"
 assert EXPECTED_ENNEADECARY[1][23][0]=="css"
 assert EXPECTED_ENNEADECARY[1][24][0]=="hent"
 assert EXPECTED_ENNEADECARY[1][25][0]=="uesc"
 assert EXPECTED_ENNEADECARY[1][26][0]=="utf7"
 assert EXPECTED_ENNEADECARY[1][27][0]=="puny"
 assert EXPECTED_ENNEADECARY[1][28][0]=="pct"
 assert EXPECTED_ENNEADECARY[1][29][0]=="qp"
 assert EXPECTED_ENNEADECARY[1][30][0]=="base91"
 assert EXPECTED_ENNEADECARY[1][31][0]=="z85"
 assert EXPECTED_ENNEADECARY[1][32][0]=="base45"
 assert EXPECTED_ENNEADECARY[1][33][0]=="base62"
 assert EXPECTED_ENNEADECARY[1][34][0]=="base58"
 assert EXPECTED_ENNEADECARY[1][35][0]=="base85"
 assert EXPECTED_ENNEADECARY[1][36][0]=="base16"
 assert EXPECTED_ENNEADECARY[1][37][0]=="base32"
 assert EXPECTED_ENNEADECARY[1][38][0]=="base64"
 assert EXPECTED_ENNEADECARY[1][39][0]=="yenc"
 assert EXPECTED_ENNEADECARY[1][40][0]=="xxe"
 assert EXPECTED_ENNEADECARY[1][41][0]=="uue"
 assert EXPECTED_ENNEADECARY[1][42][0]=="hqx"
 assert EXPECTED_ENNEADECARY[1][43][0]=="hog"
 assert EXPECTED_ENNEADECARY[1][44][0]=="grp"
 assert EXPECTED_ENNEADECARY[1][45][0]=="wad"
 assert EXPECTED_ENNEADECARY[1][46][0]=="pak"
 assert EXPECTED_ENNEADECARY[1][47][0]=="zoo"
 assert EXPECTED_ENNEADECARY[1][48][0]=="arc"
 assert EXPECTED_ENNEADECARY[1][49][0]=="lha"
 assert EXPECTED_ENNEADECARY[1][50][0]=="arj"
 assert EXPECTED_ENNEADECARY[1][51][0]=="cab"
 assert EXPECTED_ENNEADECARY[1][52][0]=="rar"
 assert EXPECTED_ENNEADECARY[1][53][0]=="ar"
 assert EXPECTED_ENNEADECARY[1][54][0]=="cpio"
 assert EXPECTED_ENNEADECARY[1][55][0]=="tar"
 assert EXPECTED_ENNEADECARY[1][56][0]=="7z"
 assert EXPECTED_ENNEADECARY[1][57][0]=="zip"
 assert EXPECTED_ENNEADECARY[1][58][0]=="zlib"
 assert EXPECTED_ENNEADECARY[1][59][0]=="gzip";assert prim[42][22][7][0]=="n_count"
 assert prim[42][22][8][0]=="enneadecary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="octodecary_digit_count"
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
 assert EXPECTED_ENNEADECARY[1][60][0]=="xz"
 for row in EXPECTED_ENNEADECARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_ENNEADECARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_enneadecary_escape_prefix():
 rows=EXPECTED_ENNEADECARY[3];prim=EXPECTED_ENNEADECARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_enneadecary_escape_variants():
 si=bH(cv())
 assert si["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==48
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_enneadecary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_enneadecary_escape_comp():
 si=bH(cv())
 assert si["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==131
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["enneadecary",
  "octodecary","heptadecary","hexadecary","pentadecary","tetradecary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert si["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert si["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_enneadecary_escape_spectrum():
 si=bH(cv())
 assert si["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_enneadecary_escape_eligible():
 si=bH(cv())
 assert si["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_enneadecary_escape_elig_ids():
 o5=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);o5+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(o5)==EXPECTED_ELIGIBLE[0]
 assert len(set(o5))==len(o5);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(o5);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_enneadecary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 o7=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert o7==sorted(o7)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_enneadecary_escape_summary():
 si=bH(cv())
 assert si["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_enneadecary_escape_bands():
 si=bH(cv())
 assert si["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_enneadecary_escape_top_shares():
 ids=cv();assert lZ(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_enneadecary_escape_top10():
 freq=iY(cv())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_enneadecary_escape_bottom10():
 freq=iY(cv())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_enneadecary_escape_dist():
 freq=iY(cv())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_enneadecary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rv(1)+gamma)<1e-9
 assert abs(qU(1)-math.pi**2/6)<1e-9;assert eJ(5)=="00101"
 assert eF(5)=="01101";assert eN(4)=="101000"
 assert bO(1)==[0];assert bO(2)==[1]
 assert bO(3)==[0,0];assert bO(4)==[1,0]
 assert dA(0)==8
 assert bx(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,
  0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bx(b"\x00","primary",64,b"\r\n")[0]==b"\\n00"
 assert bx(b"Hello","primary",64,b"\r\n")[0]==b"\\n3F\\n56\\n5D"b"\\n5D\\n5G"
 assert bx(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bx(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\n0\\n1\\nA\\nD8"
 assert bx(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert aQ(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert aQ(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bx(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert aQ(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aQ(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert bx(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert aQ(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert aQ(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bx(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert aQ(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aQ(b"\\p121\r\n","pentaesc",64,b"\r\n",[5])is None
 assert bx(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert aQ(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aQ(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert bx(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aQ(b"\\t000\\t168\r\n","triesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aQ(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bx(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bx(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bx(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bx(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bx(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bx(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bx(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\n4G\\n00"
 assert aQ(b"\\n00\r\n","primary",64,b"\r\n",[4])==b"\x00"
 assert aQ(b"\\n3F\\n56\r\n","primary",64,b"\r\n",[
  8])==b"He"
 assert aQ(b"\\nD8\r\n","primary",64,b"\r\n",[4])==b"\xff"
 assert aQ(b"\\n0a\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0b\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0c\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0d\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0e\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0f\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0g\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0h\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0i\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\nD9\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\nII\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\n0J\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert aQ(b"n00\r\n","primary",64,b"\r\n",[3])is None
 assert aQ(b"\\n0\r\n","primary",64,b"\r\n",[3])is None
 assert aQ(b"\\n0\\n1\\nA\\nD8\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert aQ(b"\\n00\r\n","minimal",64,b"\r\n",[4])is None
 assert aQ(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aQ(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert aQ(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aQ(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aQ(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aQ(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aQ(b"\\8000\\8377\r\n","octesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aQ(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aQ(b"\\7000\\7513\r\n","septesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aQ(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aQ(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aQ(b"\\t100111\r\n","ternesc",64,b"\r\n",[8
  ])is None
 assert bx(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aQ(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bx(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aQ(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aQ(b"Hi&<>$'\\n4G\\n00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert aQ(b"\\n00 \r\n","primary",64,b"\r\n",[5])is None
 assert aQ(b"\\n00\t\r\n","primary",64,b"\r\n",[5])is None
 assert aQ(b"\xff\\n00\r\n","primary",64,b"\r\n",[5
  ])is None
 mC=bx(b"foob","check",64,b"\r\n")
 qw=aQ(mC[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in mC[3]])
 assert qw[:4]==b"foob";assert len(qw)==8
 single=cT(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["enneadecary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["enneadecary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("n_count",single["data_bytes"])
 assert single["fields"][8]==("enneadecary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("octodecary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cT(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cT(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 pV=cT([f"x{i}"for i in range(70)]);assert pV["chunks"]==1
 assert pV["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"octaesc"},{"alphabet_mode":"heptaesc"},{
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
  assert cT(seq,**kw)["decode_ok"]is True,kw
 assert hB(seq)["decode_ok"]is True
 assert dT(seq)["decode_ok"]is True
 assert hM(seq)["decode_ok"]is True
 assert lS(seq)["decode_ok"]is True
 assert lN(seq)["decode_ok"]is True;assert rO(seq)["decode_ok"]is True
 assert pk(seq)["decode_ok"]is True;assert nc(seq)["decode_ok"]is True
 assert nT(seq)["decode_ok"]is True;assert qo(seq)["decode_ok"]is True
 assert it(seq)["decode_ok"]is True;assert q3(seq)["decode_ok"]is True
 assert im(seq)["decode_ok"]is True
 assert im(seq)["decode_ok"]is True
 assert ip(seq)["decode_ok"]is True;assert qZ(seq)["decode_ok"]is True
 assert qn(seq)["decode_ok"]is True;assert o2(seq)["decode_ok"]is True
 assert o3(seq)["decode_ok"]is True;assert o9(seq)["decode_ok"]is True
 assert qv(seq)["decode_ok"]is True;assert rf(seq)["decode_ok"]is True
 assert mK(seq)["decode_ok"]is True
 assert jv(seq)["decode_ok"]is True;assert q4(seq)["decode_ok"]is True
 assert ox(seq)["decode_ok"]is True;assert na(seq)["decode_ok"]is True
 assert sR(seq)["decode_ok"]is True;assert kg(seq)["decode_ok"]is True
 assert p5(seq)["decode_ok"]is True;assert lm(seq)["decode_ok"]is True
 assert nx(seq)["decode_ok"]is True;assert p1(seq)["decode_ok"]is True
 assert ny(seq)["decode_ok"]is True;assert p3(seq)["decode_ok"]is True
 assert jA(seq)["decode_ok"]is True;assert pX(seq)["decode_ok"]is True
 assert oz(seq)["decode_ok"]is True
 assert iB(seq)["decode_ok"]is True
 assert g2(seq)["decode_ok"]is True
 assert nB(seq)["decode_ok"]is True;assert rc(seq)["decode_ok"]is True
 assert fn(seq)==rc(seq)["total"];empty=bH([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["enneadecary"][3]==()
 qz=bH(["a"]*20);assert qz["eligible"][0]==1
 assert qz["plugin"][0]==0.0;assert qz["primary"]>0.0
 nI=["a","b","a","c","a","b"];mixed=bH(nI)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert se(seq)["decode_ok"]is True
 assert i0(seq)["decode_ok"]is True
 assert od(seq)["decode_ok"]is True;assert nW(seq)["decode_ok"]is True
 assert kC(seq)["decode_ok"]is True;assert p4(seq)["decode_ok"]is True
def test_analyze_results_identifier_enneadecary_escape_first_last():
 ids=cv();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert iJ()==EXPECTED_DOC_ANCHORS
 assert dH()==EXPECTED_DOC_OCCURRENCES
