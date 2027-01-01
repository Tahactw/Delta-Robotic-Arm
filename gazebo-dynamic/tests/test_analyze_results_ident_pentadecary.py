"""Static parity contract (#8984): scripts/analyze_results.py identifier-pentadecary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_pentadecary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_pentadecary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_PENTADECARY,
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
def cj():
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
def iI(ids):
 return Counter(ids)
def gn(ids,target):
 return sorted(x for x,f in iI(ids).items()if f==target)
def nq(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def rL(vals):
 return sum(vals)/len(vals)if vals else 0.0
def rX(vals):
 if not vals:
  return 0.0
 mu=rL(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(rL(vals)),r12(nq(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def cO(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rc(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def qE(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def rQ(freqs,n=None,v=None,js=None,nc=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nc is None:
  nc=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nc):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rc(big_a+1)-sum(((f+a)/big_a)*rc(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);rH=rows[0]if rows else None
 for r in rows:
  if rH is None or r["w"]>rH["w"]:
   rH=r
 return{"rows":rows,"primary":primary,"map":rH,"n":n,"v":v}
hA=0.5772156649015328606
def cJ(k):
 po=sum(1/j for j in range(1,k));psi_k= -hA+po
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 pu=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*pu
def cK(freq):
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
def do(ids):
 freq=iI(ids);n,v=len(ids),len(freq)
 kl=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 i7=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kl],[(label,0.0)for label in
   i7],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=cO(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 rU=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+cJ(f))for f in freq.
  values())
 oZ=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=oZ*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  pG=0.0
  for ident,f in freq.items():
   r6=dict(freq);r6[ident]-=1;pG+=(f/n)*cO(r6)
  m0=n*h-(n-1)*pG
 else:
  m0=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 rm=[("miller_madow",h+corr),("panzeri_treves",rU),(
  "grassberger",grassberger),("hausser_strimmer",cK(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",m0)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 se=sum(1 for f in freq.values()if f>10)
 q9=sum(1 for f in freq.values()if 2<=f<=10)
 j2=(se+q9/theta if theta>0 else float(v))
 if oZ>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/oZ*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/oZ+v1/oZ*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 iL=(v/oZ if oZ>0 else float(v))
 qm=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",j2),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  iL),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return rm,qm,sd_b
def gN(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rc(big_a+1)-sum(((f+beta)/big_a)*rc(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def fO(freqs,r7):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or r7>=1:
  return 0.0
 return-sum((1-r7)*(f/n)*math.log((1-r7)*(f/n))for f in freqs)
def sz(freqs,r7,split):
 base=fO(freqs,r7)
 if r7>0 and split>0:
  return base+r7*math.log(split/r7)
 return base
def lQ(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);r7=v1/(n+v1)if n+v1>0 else 0.0
 return(fO(freqs,r7),sz(freqs,r7,v1),r7)
def km(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def ir(ps,qs):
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
def kn_qs(freqs,o6=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=o6*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-o6,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fw(freq):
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
 _,_,_,_,c1,c2,c3=fw(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def kT(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return km(qs),km(qms),lam
def gZ(freq):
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
def kS(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(km(jm_qs(freqs)),gZ(freq))
def pw(freq,nZ=5,o6=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>nZ for f in freqs];ra=n if n_q is None else n_q
 qs=[(f-o6)/ra if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);r7=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sj=sum(u for u,s in zip(lower,seen)if not s)
  alpha=r7/sj if sj else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":km(qs),"alpha":alpha,"r":r7,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def gY(freq):
 raw=pw(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,nZ=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>nZ for f in freqs];ra=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/ra if s and ra else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":km(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def lz(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def eD(freq,kmax=10,qK=False,use_z=True,ji=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 pZ=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(pZ):
  q=pZ[idx-1]if idx else 0;t=(pZ[idx+1]if idx+1<len(pZ)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in pZ if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if ji is not None:
  b=ji;a=rL([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if qK else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=rL(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def nO(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sh(freq,kmax=10,qK=False,use_z=True,ji=None,
 r7=None,o6="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=eD(freq,kmax=kmax,qK=
  qK,use_z=use_z,ji=ji)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if r7 is None else r7
 def pl(k):
  if o6=="none":
   return float(k)
  if o6=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return nO(k,b)
 fstars=[pl(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":km(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jf(freq):
 raw=sh(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def cL(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def gX(sA):
 items=sorted(sA.items())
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
def by(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hp(freq):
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
def dA(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=gX(freq);h_bits=cO(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def e5(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mg(x):
 return math.ceil(math.log2(x))if x>1 else 0
def kZ(seq):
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
def rD(seq,lP=None):
 parse=kZ(seq);v=(len(set(seq))if lP is None else lP)
 literal=mg(max(v,1))
 bits=sum(mg(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mg(max(parse["dict_size"],1))
 return parse,float(bits)
def rE(seq):
 n=len(seq);freq=iI(seq)
 h_bits=(cO(freq)/math.log(2)if n else 0.0);parse,bits=rD(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def lF(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jd(seq):
 sent="__sentinel__";rZ=set(seq)
 while sent in rZ:
  sent+="_"
 return sent
def hv(ranks):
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
def li(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sd(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bz(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def oS(seq,fE="first",pT=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=lF)
 if fE=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=bP([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jd(seq);ext=seq+[sent]
  if fE=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hv([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sd(last)
 if pT is not None:
  g9=list(pT)
 elif sent is not None:
  g9=[sent]+alphabet
 else:
  g9=alphabet
 mtf=li(last,g9)
 h_mtf_bits=bz(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bz(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 mo=[];idx=primary_index
 for _ in range(m):
  mo.append(last[idx]);idx=lf[idx]
 r5=mo[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  r5==ext,}
def qa(seq,np=2,method="C",lM=True,pR=None):
 seq=list(seq);n=len(seq);su=len(set(seq))
 sv=(su if pR is None else pR)
 contexts={o:{}for o in range(np+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;i1=None
  for order in range(np,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();q6=contexts[order].get(ctx)
   if not q6:
    escape_counts[order]+=1
    continue
   total=sum(q6.values());distinct=len(q6);c=q6.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;i1=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if i1 is None:
   i1= -1;prob*=(1/sv if sv>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(i1)
  if lM or i1<0:
   top=np
  else:
   top=i1
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   q6=contexts[order].setdefault(ctx,Counter());q6[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nd(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def o2(seq,no=2,alpha=0.5,prior=0.5,jW=None):
 seq=list(seq);n=len(seq);su=len(set(seq))
 ss=(su if jW is None else jW);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def rP(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(no,t)+1)]
  for ctx in path:
   rP(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*ss)if ss>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  i8=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if ss>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*ss))
  mk=None;mj=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==no:
    new_pw=node["log_pe"]
   else:
    if mk is not None:
     node["sum_child"]+=(mj-mk)
    new_pw=nd(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mk,mj=old_pw,new_pw
  delta=nodes[()]["log_pw"]-i8;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def pW(node,depth,no=2,prior=0.5):
 if depth==no:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def i5(seq,tie="min_repr",kc="overlap",nZ=2,cap=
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
  if kc=="nonoverlap":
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
  if best<nZ:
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
def fd(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fd(a,rules)+fd(b,rules)
def eA(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=i5(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mg(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def o8(seq,alpha0=0.5,nZ=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def nt(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[nt(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  if st["tc"][x]>=nZ and(not guard or bQ>st["tc"][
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
def nE(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def ga(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def ou(freq,m,alloc="primary"):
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
def nG(seq,m=None,alloc="primary",ek="asc",rq=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=iI(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if ek=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=ga(freq)
 q=ou(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nw=(list(range(n))if rq else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nw:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rg=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rg+math.log2(x_final)
 else:
  total_bits=float(8*(rg+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qx=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qx[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qx[slot]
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
 pf=list(reversed(seq))if rq else list(seq)
 decode_ok=bool(ok and decoded==pf)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rg,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rg-len
  (stack),"decoded":decoded}
def gb(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def nX(seq,table_l=None,alloc="primary",ek="asc",
 rq=False,end_state=None,ht=None,spread=2654435761):
 seq=list(seq);freq=iI(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if ek=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=ga(freq)
 q=ou(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gb(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nw=(list(range(n))if rq else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nw:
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
 initial=cur;rg=sum(nb_by_pos)
 if ht is None:
  ht=r_bits
 total_bits=float(ht+rg)if n else 0.0;stack=list(emitted)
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
 pf=list(reversed(seq))if rq else list(seq)
 decode_ok=bool(ok and decoded==pf and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rg,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rg if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fn(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fm(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fn(m)
 return q+1+(b-1 if rem<cutoff else b)
def dz(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fn(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def fB(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return ga(freq)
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
def iK(ids,nF="freq_desc",rp=None,unary="zeros_one"):
 ids=list(ids);freq=iI(ids);order=fB(ids,freq,nF)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rp is not None:
  m_star=rp
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fm(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fm(r,m_star)for r in occ_ranks]
 codewords={x:dz(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fn(m_star);ok=True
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
def dw(v):
 return 2*(v.bit_length()-1)+1
def dv(v):
 fl=v.bit_length()-1
 return dw(fl+1)+fl
def dx(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fh(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def et(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def ep(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return et(fl+1)+suffix
def ex(v):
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
def eG(v):
 return"0"*(v-1)+"1"
hz=(("delta",ep,dv),("gamma",
 et,dw),("omega",ex,dx)
 ,("fibonacci",bR,fh),("unary",eG,
 lambda v:v))
def eR(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def eQ(bits,pos):
 head,pos=eR(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def eS(bits,pos):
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
dH={"delta":eQ,"gamma":eR,"omega":
 eS}
def ki(ids,nF="freq_desc",offset=0):
 ids=list(ids);freq=iI(ids);order=fB(ids,freq,nF)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in hz:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=dH[label](bits,pos)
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
def lu(freq,limit=10,m3=False,qA=False,
 eu=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mg(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=ga(freq);rank={x:i for i,x in enumerate(asc)}
 def sk(x):
  return-rank[x]if qA else rank[x]
 sl=[(freq[x],0,sk(x),x)for x in asc]
 sl.sort(key=lambda t:(t[0],t[1],t[2]))
 if eu:
  queue=sorted(sl,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sl)
 for _level in range(used,1,-1):
  p5=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];p5.append((a[0]+b[0],1,len(p5),(a,b)))
  merged=sl+p5
  merged.sort(key=lambda t:(t[0],-t[1]if m3 else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def rW(ids,limit=10,**kw):
 ids=list(ids);freq=iI(ids)
 lengths,feasible,used=lu(freq,limit,**kw);codewords={}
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
oi="\uffffNYT"
def ot(counts,distinct,lk,iP,fq):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fq is not None:
   weight=counts.get(x,0)+(fq or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if iP:
  heap.append((lk,0,oi,len(distinct),("leaf",oi)))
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
def jA(seq,bitstring,distinct,width,kQ,lk,
 ly,fq):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rw=(ly or fq is not None or len(counts)<v)
  root,_paths,qU=ot(counts,distinct,lk,rw,
   fq)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==oi:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(kQ):
    return False,pos,len(bitstring)-pos
   symbol=kQ[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def qW(seq,lk=1.0,ly=False,iQ="id_asc",
 jo=False,fN=False,fq=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jo:
  width=mg(v+1)
 else:
  width=mg(v)
 if iQ=="first":
  kQ=[]
  for x in seq:
   if x not in kQ:
    kQ.append(x)
 else:
  kQ=list(distinct)
 pt={x:i for i,x in enumerate(kQ)};counts={};rows=[];mc=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  i9=x in counts;gI=counts.get(x,0)
  if fN:
   counts[x]=gI+1
  rw=(ly or fq is not None or len(counts)<v)
  _root,paths,qU=ot(counts,distinct,lk,rw,
   fq)
  if i9:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fq is not None or i9 or fN:
   code=paths[x]
   if i9:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   pY=paths[oi];fixed=format(pt[x],"b").zfill(width)if width else""
   code=pY+fixed;split[0]+=len(pY);split[1]+=width
  if not i9:
   first_bits[x]=len(code)
  cum+=len(code);mc.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,i9,gI,code,len(code),cum))
  if not fN:
   counts[x]=gI+1
 bitstring="".join(mc)
 fp=(ly or fq is not None or len(counts)<v)
 _root,final_paths,final_depths=ot(counts,distinct,lk,
  fp,fq)
 if fN:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=jA(seq,bitstring,distinct,width,
   kQ,lk,ly,fq)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def e6(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mg(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;ru=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,oi,v,nyt))
  ru(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);oW=c1 or c2
   if oW:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    oW))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def jM(seq,i,window,max_len,overlap,jl):
 n=len(seq);oQ,best_d=0,0;rJ=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=rJ if overlap else min(rJ,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>oQ or(jl and ell==oQ and ell>0):
   oQ,best_d=ell,d
   if oQ==rJ and not jl:
    break
 return oQ,best_d
def nk(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jl=False,g0=True,ld=True,fu=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mg(v)if v>1 else 0;kX=(1 if g0 else 0)+width
 mv=mg(window)if window>1 else 0
 py=mg(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,qT=jM(seq,i+1,window,max_len,overlap,jl
    )
   if pb>=ell+1:
    gP=True
  if gP:
   charge=kX;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if ld else 0)+mv+py);cum+=charge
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
def f4(seq,order):
 freq=iI(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return ga(freq)
def k5(codes,initial,offset=0,cap=None,oU=None,le=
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
  out.extend(cur);skip=(le is not None and len(prev)>=le)
  if not skip:
   if cap is not None and oU=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and oU=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def pN(seq,order="sorted",offset=0,cap=None,oU=None,
 le=None,lR="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=f4(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if le is not None and len(w)>=le:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and oU=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and oU=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,qV,rO in raw:
  if lR=="fixed_final":
   width=mg(max(2,final_size))
  elif lR=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mg(vv))
  elif lR=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mg(rO+1))
  else:
   width=max(1,mg(rO))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,rO),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,rO))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=k5([e[2]for e in emissions],initial,offset=offset,cap=cap,
  oU=oU,le=le)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def br(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);lN=limit if feasible else mg(m)
 order={x:i for i,x in enumerate(alphabet)}
 sl=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sl)
 for _level in range(lN,1,-1):
  p5=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];p5.append((a[0]+b[0],1,len(p5),(a,b)))
  queue=sorted(sl+p5,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def jD(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def gM(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jl=False,header_mode="primary",iv=4,pP=15,
 pk=False,kD=False,oV=False,g2=False,
 cf=None):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if g2:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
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
 if oV:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=br(freq,alphabet,pP)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=jD(lengths,alphabet)
  pE={x:codes[x]for x in ll_alphabet if x in codes}
  kh={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pk:
   w_ll=mg(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=br(ll_freq,ll_alphabet,pP)
  if kD:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=br(dist_freq,dist_alphabet,pP)
  pE=jD(ll_lengths,ll_alphabet)
  kh=jD(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif oV:
  header=3+iv*len(alphabet)
 else:
  kY=(len(ll_alphabet)if cf is None else
   cf)
  header=(3+iv*kY+iv*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;jX=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   jX.append(pE[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);jX.append(pE[("len",ell)])
   jX.append(kh[arg])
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
 jX.append(pE[("eob",)]);bits="".join(jX)
 rev_ll={c:x for x,c in pE.items()}
 qk={c:x for x,c in kh.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qk),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qk:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qk[hit_d]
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
def cW(seq,pos,fi,mode):
 if mode=="single":
  return 0
 if fi:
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
  if fi:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bF(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def ij(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jl=False,gH="primary",nK=4,iv=4
 ,header_mode="primary",pP=15,g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if g2:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 gG=[];rV=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rV.append((start,arg))
  else:
   nR=rV[0][0]if rV else start
   gG.append((nR,list(rV),ell,arg));rV=[]
 if rV:
  gG.append((rV[0][0],list(rV),0,0))
 n_ctx=bF(gH);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fi=True
 for _start,lits,_ell,_d in gG:
  for pos1,sym in lits:
   ctx=cW(seq,pos1-1,fi,gH);fi=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[br(lit_freq[c],distinct,64 if pP is
  None else pP)for c in range(n_ctx)]
 m7=[jD(lit_lengths[c],distinct)for c in range(n_ctx)]
 mn=sorted({(len(lits),ell)for _s,lits,ell,_d in gG})
 cmd_alphabet=mn+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in gG:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=br(cmd_freq,cmd_alphabet,64 if pP is
  None else pP)
 mm=jD(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(nK)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*nK;explicit=0;gE=[]
 for _s,_lits,ell,d in gG:
  if not ell:
   gE.append(None)
   continue
  if nK and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;gE.append(sym)
  if nK:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:nK]
 dist_lengths=br(dist_freq,dist_alphabet,64 if pP
  is None else pP)
 kh=jD(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+iv*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;jX=[]
 for idx,(start,lits,ell,d)in enumerate(gG,1):
  pair=(len(lits),ell);q4=cmd_lengths[pair];jX.append(mm[pair])
  pC=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   pC.append(ln);jX.append(m7[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  o7=0
  if ell:
   sym_d=gE[idx-1];o7=dist_lengths[sym_d]
   jX.append(kh[sym_d]);kb=start+len(lits)
   for j in range(ell):
    allocated[kb-1+j]+=(q4+o7)/ell
    covered_counts[seq[kb-1+j]]+=1
  charge=q4+sum(pC)+o7;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),q4,
   o7,tuple(pC),sum(pC),charge,payload))
  gJ=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);gJ+=seq[cs-1:cs-1+ell]
  for x in set(gJ):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 jX.append(mm[("eob",)]);bits="".join(jX)
 r8={c:x for x,c in mm.items()}
 r9=[{c:x for x,c in codes.items()}for codes in m7]
 qk={c:x for x,c in kh.items()}
 rI=max((len(c)for c in r8),default=0)
 rK=[max((len(c)for c in rev),default=0)for rev in r9]
 pQ=max((len(c)for c in qk),default=0)
 def qf(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;o5=[];b9=True
 while True:
  sym,pos2=qf(r8,pos,rI)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if gH=="single":
    ctx=0
   elif b9:
    base=0;ctx=(2*base+(len(decoded)%2)if gH=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if gH=="primary":
     ctx=base
    elif gH=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   b9=False;lit,pos2=qf(r9[ctx],pos,rK[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qf(qk,pos,pQ)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(o5):
     ok=False
     break
    d=o5[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if nK:
    o5=[d]+[x for x in o5 if x!=d];o5=o5[:nK]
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
def jF(sA,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 so=sum(sA.get(x,0)for x in alphabet)
 if rest<=0 or so<=0:
  return q
 raw={x:rest*sA.get(x,0)/so for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-sA.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oh(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jl=False,nK=3,fse_l=4096,g1="fse",
 iv=4,header_mode="primary",pP=15,g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if g2:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qu=[];rV=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rV.append((start,arg))
  else:
   nT=rV[0][0]if rV else start
   qu.append((nT,list(rV),ell,arg));rV=[]
 if rV:
  qu.append((rV[0][0],list(rV),0,0))
 fr=[];iT=[]
 for _s,lits,_ell,_d in qu:
  for pos1,sym in lits:
   fr.append(pos1);iT.append(sym)
 lit_n=len(iT);lit_freq=Counter(iT);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=jF(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,64 if pP is
   None else pP)
  for pos1,sym in zip(fr,iT):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  iJ=list(iT);fse_ok=True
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
   x=iT[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fr[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;iJ=[]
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
   iJ.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and iJ==iT and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qu})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qu);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qu if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qu if ell);ring=[]
 ring_hits=[0]*nK;explicit=0;repeat_n=0;lB=[]
 for _s,_lits,ell,d in qu:
  if not ell:
   lB.append(None)
   continue
  if nK and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  lB.append(sym)
  if nK:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:nK]
 lr={s for s in lB if s}
 of_alphabet=([("R",k+1)for k in range(nK)if("R",k+1)in lr
  ]+sorted((s for s in lr if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in lB if s)
 limit=64 if pP is None else pP
 ll_lengths=br(ll_freq,ll_alphabet,limit)
 ml_lengths=br(ml_freq,ml_alphabet,limit)
 of_lengths=br(of_freq,of_alphabet,limit)
 pE=jD(ll_lengths,ll_alphabet)
 pS=jD(ml_lengths,ml_alphabet)
 p2=jD(of_lengths,of_alphabet)
 cb=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+iv*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cb)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qr=0;ke=0;jX=[];iB=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qu,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=lB[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+iB
  if ell:
   kb=start+ll
   for j in range(ell):
    allocated[kb-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kb-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;ke+=charge
  qr+=ll_len+ml_len+of_len;jX.append(pE[ll])
  if ell:
   jX.append(pS[ell]);jX.append(p2[of_sym])
  j9=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,j9,lit_nb,ll_len,ml_len,
   of_len,charge,ke))
  gJ=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gJ+=seq[cs-1:cs-1+ell]
  for x in set(gJ):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qr+=eob_len;jX.append(pE[("eob",)])
 bits="".join(jX);payload=lit_bits+qr
 rev_ll={c:x for x,c in pE.items()};rev_ml={c:x for x,c in pS.items()}
 rev_of={c:x for x,c in p2.items()}
 def qf(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];m9=list(iJ);pos=0;ok=fse_ok;o5=[]
 while ok:
  sym,pos2=qf(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(m9):
   ok=False
   break
  decoded.extend(m9[:ll]);m9=m9[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qf(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qf(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(o5):
    ok=False
    break
   d=o5[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if nK:
   o5=[d]+[x for x in o5 if x!=d];o5=o5[:nK]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not m9 and pos==qr==len(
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
def pH(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jl=False,hc=16,g1="fixed",lI=
 8,header_mode="primary",g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 width_v=max(1,mg(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g2:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qu=[];rV=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rV.append((start,arg))
  else:
   nT=rV[0][0]if rV else start
   qu.append((nT,list(rV),ell,arg));rV=[]
 if rV:
  qu.append((rV[0][0],list(rV),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qu for _p,sym in lits)
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def mL(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ke=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qu,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*mL(ll);ml_ext=8*mL(ell-4)if ell else 0
  p3=hc if ell else 0
  charge=(lI+ll_ext+ml_ext+p3+lit_bits);ke+=charge
  split["token"]+=lI;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=p3;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kb=start+ll;per=(lI+ll_ext+ml_ext+p3)/ell
   for j in range(ell):
    allocated[kb-1+j]+=per;covered_counts[seq[kb-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,lI,lit_bits,ll_ext,ml_ext,
   p3,charge,ke))
  gJ=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gJ+=seq[cs-1:cs-1+ell]
  for x in set(gJ):
   covering_counts[x]+=1
 payload=ke;decoded=[]
 m9=[sym for _s,lits,_e,_d in qu for _p,sym in lits];ok=True
 for _start,lits,ell,d in qu:
  ll=len(lits)
  if ll>len(m9):
   ok=False
   break
  decoded.extend(m9[:ll]);m9=m9[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not m9)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jj(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jl=False,mp="cheapest",g1="fixed",
 fy="primary",qB="primary",g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 width_v=max(1,mg(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g2:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mE=[];rV=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rV.append((start,arg))
  else:
   if rV:
    mE.append((rV[0][0],list(rV),0,0));rV=[]
   mE.append((start,[],ell,arg))
 if rV:
  mE.append((rV[0][0],list(rV),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mE for _p,sym in lits)
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nW(ll):
  if qB=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def ip(ell,d):
  if mp=="copy2":
   return 24,"copy_2"
  if mp=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fy!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ke=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(mE,1):
  if lits:
   ll=len(lits);tag=8*nW(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ke+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ke))
   gJ=[sym for _p,sym in lits]
  else:
   charge,label=ip(ell,d);ke+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ke))
   gJ=seq[start-1:start-1+ell]
  for x in set(gJ):
   covering_counts[x]+=1
 payload=ke;decoded=[]
 m9=[sym for _s,lits,_e,_d in mE for _p,sym in lits];ok=True
 for _start,lits,ell,d in mE:
  ll=len(lits)
  if ll>len(m9):
   ok=False
   break
  decoded.extend(m9[:ll]);m9=m9[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not m9)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def pM(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jl=False,mp="cheapest",g1="fixed",
 header_mode="primary",qB="primary",g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 width_v=max(1,mg(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g2:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mE=[];rV=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rV.append((start,arg))
  else:
   if rV:
    mE.append((rV[0][0],list(rV),0,0));rV=[]
   mE.append((start,[],ell,arg))
 if rV:
  mE.append((rV[0][0],list(rV),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mE for _p,sym in lits)
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nW(ll):
  if qB=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def ip(ell,d):
  if mp=="medium":
   return 24,"medium_copy"
  if mp=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 kK=0
 if header_mode!="excluded":
  kK=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ke=0
 split={"header":kK//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":kK//2}
 for idx,(start,lits,ell,d)in enumerate(mE,1):
  if lits:
   ll=len(lits);tag=8*nW(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ke+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ke))
   gJ=[sym for _p,sym in lits]
  else:
   charge,label=ip(ell,d);ke+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ke))
   gJ=seq[start-1:start-1+ell]
  for x in set(gJ):
   covering_counts[x]+=1
 payload=ke;decoded=[]
 m9=[sym for _s,lits,_e,_d in mE for _p,sym in lits];ok=True
 for _start,lits,ell,d in mE:
  ll=len(lits)
  if ll>len(m9):
   ok=False
   break
  decoded.extend(m9[:ll]);m9=m9[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=kK+payload;ok=bool(ok and decoded==seq and not m9)
 return{"total":total,"header":kK,"preamble":kK,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nh(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jl=False,qg=4,g1="fixed",header_mode=
 "primary",g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 width_v=max(1,mg(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g2:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;kJ=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ke=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];nJ= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;gJ=[arg]
  else:
   d=arg;pz=mg(ell)
   if qg>0 and d in ring:
    nJ=ring.index(d);charge=4+pz;split["rep_match"]+=charge
   else:
    nJ= -1;charge=20+pz;split["explicit_match"]+=charge
   if qg>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qg:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   gJ=seq[start-1:start-1+ell]
  ke+=charge
  elements.append((idx,kind,start,ell,d,nJ,charge,ke))
  for x in set(gJ):
   covering_counts[x]+=1
 payload=ke;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=kJ+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":kJ,"preamble":kJ,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def pK(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jl=False,sb=32,g1="fixed",header_mode=
 "primary",nZ=8,g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 width_v=max(1,mg(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g2:
   raw.append(("literal",i));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sb):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ke=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hh=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hh;split["control"]+=8;split["literal_payload"]+=hh
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   gJ=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,ke+charge))
  else:
   _k,start,d,ell=item
   if ell<=nZ:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gJ=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,ke+charge))
  ke+=charge
  for x in set(gJ):
   covering_counts[x]+=1
 payload=ke;decoded=[];ok=True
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
def ng(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jl=False,block=8,g1="fixed",header_mode=
 "primary",match_charge=16,g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 width_v=max(1,mg(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g2:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rx=len(raw)
 blocks=(rx+block-1)//block if rx else 0;full_blocks=rx//block
 partial_items=rx%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ke=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  ih=block if idx<=full_blocks*block else partial_items
  lc=8.0/ih if ih else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lc
   allocated[start]+=charge;gJ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lc;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gJ=seq[start:start+ell]
  ke+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ke if ke!=int(ke)else int(
   ke)))
  for x in set(gJ):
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
def nj(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jl=False,block=8,g1="fixed",header_mode=
 "primary",match_charge=16,g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 width_v=max(1,mg(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if g2:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jM(seq,i,window,max_len,overlap,jl)
  gP=ell<min_match
  if lazy and not gP and i+1<n:
   pb,_dn=jM(seq,i+1,window,max_len,overlap,jl)
   if pb>=ell+1:
    gP=True
  if gP:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rx=len(raw)
 blocks=(rx+block-1)//block if rx else 0;full_blocks=rx//block
 partial_items=rx%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ke=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  ih=block if idx<=full_blocks*block else partial_items
  lc=8.0/ih if ih else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lc
   allocated[start]+=charge;gJ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lc;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gJ=seq[start:start+ell]
  ke+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ke if ke!=int(ke)else int(
   ke)))
  for x in set(gJ):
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
def f3(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def k2(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jl=False,block=8,g1="fixed",header_mode=
 "primary",match_charge=16,g2=False,cd=None):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 width_v=max(1,mg(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if g2:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cd if cd else f3(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=jM(chunk,i,eff_w,cap,overlap,jl);gP=ell<min_match
   if lazy and not gP and i+1<len(chunk):
    lb2=cd if cd else f3(i+1)
    pb,_dn=jM(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jl)
    if pb>=ell+1:
     gP=True
   if gP:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if g1=="huffman":
  lit_lengths=br(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 dC=[0]*len(chunks)
 for item in raw:
  dC[item[0]]+=1
 blocks=sum((c+block-1)//block for c in dC)
 full_blocks=sum(c//block for c in dC)
 partial_blocks=sum(1 for c in dC if c%block)
 partial_items=dC[-1]%block if dC else 0;oY=Counter()
 ii=[];kR=[]
 for item in raw:
  ci=item[0];hj=oY[ci];oY[ci]+=1;bi=hj//block
  kR.append((ci,bi))
 ig=Counter(kR);block_starts=[];ja=set()
 for item,key in zip(raw,kR):
  if key not in ja:
   ja.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ke=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 ez=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lc=8.0/ig[kR[idx-1]]
  gW=(16.0/dC[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lc+gW;allocated[start]+=charge
   gJ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lc+gW
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gJ=seq[start:start+ell]
  ez[ci]+=base;ke+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),ke if ke!=int(ke)else
   int(ke)))
  for x in set(gJ):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  qZ=(dC[ci]+block-1)//block
  ez[ci]+=8*qZ+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),dC[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),ez[ci])for ci in range(len(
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
def l3(of,ring,i6):
 if i6 and of in ring:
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
 if i6:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def pO(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jl=False,i6=True,g1=
 "huffman",header_mode="primary",kt=0,g2=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 pt={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mg(v))if v>1 else 1
 jZ=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(jZ):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if g2:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pt[block[i]],None
     ))
    i+=1
    continue
   ell,d=jM(block,i,window,max_len,overlap,jl)
   gP=ell<min_match
   if lazy and not gP and i+1<len(block):
    pb,_dn=jM(block,i+1,window,max_len,overlap,jl)
    if pb>=ell+1:
     gP=True
   if gP:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pt[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=l3(d,ring,i6);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 dB=[0]*len(jZ)
 for item in raw:
  dB[item[0]]+=1
 g6=[];ev=[];block_headers=[]
 for bi in range(len(jZ)):
  items=[r for r in raw if r[0]==bi];nn=Counter(r[9]for r in items)
  pA=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=gX(nn);ll,_,_=gX(pA)
  g6.append(ml);ev.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nn)+4*len(pA))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ke=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 ey=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and g1=="fixed":
   nm=width_v
  else:
   nm=g6[bi][sym]
  iR=ev[bi][ls]if ls is not None else 0
  kr=extra+(kt if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nm;split["length_tree"]+=iR
  split["extra_offset"]+=kr;ia=nm+iR+kr
  element_bases.append(ia)
  gW=(block_headers[bi]/dB[bi]if dB[
   bi]else 0.0)
  charge=ia+gW
  if kind=="literal":
   allocated[start]+=charge;gJ=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gJ=seq[start:start+ell]
  ey[bi]+=ia;ke+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),ke if ke!=int(
   ke)else int(ke)))
  for x in set(gJ):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(jZ):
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
     if i6:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if i6:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),dB[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),ey[bi])for bi in range(len(
  jZ)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(jZ),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in g6),"length_distinct":sum(
  len(x)for x in ev),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bG(sc):
 bits=bin(sc+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def j0(seq,block_size=4096,sp=True,sq=True,sr=True
 ,eB=False,group_size=50,header_mode="primary",iE=
 False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq))
 jZ=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];rM=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];gV=0;ke=0.0;decoded=[];ok=True
 for bi,block in enumerate(jZ):
  base=bi*block_size;em=ga(set(block));sent=jd(block)
  if eB:
   alphabet=[sent]+em
  else:
   alphabet=em+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sp:
   ext=block+[sent];order=bP([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   iq=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   iq=[base+j for j in range(len(block))]
  if sq:
   mtf=li(last,alphabet)
  else:
   mtf=[]
  rM.extend(mtf)
  dn=([ln for val,ln in sd(mtf)if val==0]if sq
   else[])
  zero_runs.extend(dn);coded=[]
  if sq:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sr:
     sc=1
     while j+sc<len(mtf)and mtf[j+sc]==0:
      sc+=1
     cover=tuple(range(j,j+sc))
     for sym in bG(sc):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sc
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;im=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;im=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if iE:
   width=max(1,mg(im))if im>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    im)}
   lG=0
  else:
   lengths=br(freq,list(range(im)),20);lG=5
   qb=lengths[0]
   for sym in range(im):
    lG+=1+2*abs(lengths[sym]-qb);qb=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(im))
  groups= -(-len(coded)//group_size);gV+=groups;fD=3+15+groups
  iM=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  ka=sum(lengths[sym]for sym,_k,_c in coded)
  p4=(iM+fD+lG);block_headers.append(iM)
  block_overheads.append(p4);split["block_header"]+=iM
  split["selector"]+=fD;split["table_header"]+=lG
  split["coded"]+=ka
  per_block.append((bi,len(block),a_size,primary_index,len(
   dn),len(coded),groups,p4+ka))
  spread=(p4+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+p4/len(coded);ke+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),ke if ke!=int(ke)else
    int(ke)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);nM=set()
   for j in cover:
    pos=iq[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;nM.add(seq[pos])
   for x in nM:
    covering_counts[x]+=1
  if sq:
   for j,v in enumerate(mtf):
    if v==0 and iq[j]is not None:
     covered_counts[seq[iq[j]]]+=1
  sl=[sym for sym,_k,_c in coded]
  if iE:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sl)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=jD(lengths,list(range(im)))
   bitstr="".join(codes[sym]for sym in sl)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sl or consumed!=ka:
   ok=False
  if sq:
   rN=[];rV=[]
   for sym in got:
    if sym==eob:
     break
    if sr and sym in(0,1):
     rV.append(sym)
     continue
    if rV:
     sc=sum((d+1)*(1<<k)for k,d in enumerate(rV))
     rN.extend([0]*sc);rV=[]
    rN.append(0 if sym==0 else sym-1)
   if rV:
    sc=sum((d+1)*(1<<k)for k,d in enumerate(rV))
    rN.extend([0]*sc)
   lst=list(alphabet);px=[]
   for idx in rN:
    x=lst[idx];px.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   px=[alphabet[sym]for sym in got if sym!=eob]
  if sp:
   starts={}
   for pos,x in enumerate(sorted(px,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in px:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   mo=[];idx=primary_index
   for _ in range(len(px)):
    mo.append(px[idx]);idx=lf[idx]
   r5=mo[::-1];md=r5[:-1]
   if r5!=ext:
    ok=False
  else:
   md=px
  if md!=block:
   ok=False
  decoded.extend(md)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(jZ),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":rM,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":gV,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dl(value):
 return 8*(-(-max(1,value.bit_length())//7))
def sB(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jl=False,qg=4,cI=
 False,cl=True,j5="choice",container_mode=
 "primary",ft=2):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 wlit=max(1,mg(v))if v else 0
 j7=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;ke=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(j7):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=jM(chunk,i,window,max_len,overlap,jl)
   gP=ell<min_match
   if lazy and not gP and i+1<m:
    pb,_dn=jM(chunk,i+1,window,max_len,overlap,jl)
    if pb>=ell+1:
     gP=True
   if gP:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];lI=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=ft+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pz=mg(ell)
    if qg>0 and arg in ring:
     slot=ring.index(arg);charge=4+pz;tkind="rep_match"
    else:
     slot= -1;charge=20+pz;tkind="explicit_match"
    if qg>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qg:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lI+=charge
  props=8 if(cl or ci==0)else 0;iV=40+props
  g5=lI+32;fL=24;eI=m*wlit
  if j5=="uncompressed":
   choice="uncompressed"
  elif j5=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if iV+g5<=fL+
    eI else"uncompressed")
  if cI or ci==0:
   reset="dict+state+props"
  elif cl:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   iM=iV;hh=g5
  else:
   iM=fL;hh=eI;reset="uncompressed"
  chunk_headers+=iM;chunk_payloads+=hh
  sf=(fL+eI-iM-hh)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iM,hh,sf))
  counts[choice+"_chunk"]+=1;spread=iM/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kj=32/m
   for t in range(m):
    allocated[base+t]+=kj
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;ke+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ke))
    element_bases.append(charge);gJ=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(gJ):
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
   ke+=hh
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hh,ke))
   element_bases.append(hh)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 j3=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+j3)//8
  )
 varints=(dl(1),dl(unpadded),dl(n)
  )
 mZ=8+sum(varints);kP=mZ+(-mZ)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":j3,"index":kP,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(j7),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dM=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
cT=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
cS=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cn=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cw(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(dM)-1):
  if dM[idx]<=ml<dM[idx+1]:
   return(257+idx,dM[idx],cT[idx])
 return 285,258,0
def bU(of):
 of=min(max(of,1),32768)
 for idx in range(len(cS)-1):
  if cS[idx]<=of<cS[idx+1]:
   return(idx,cS[idx],cn[idx])
 return(29,cS[29],cn[29])
def lZ(lengths):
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
def mS(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jl=False,jY="dynamic",container_mode="primary",
 iX=None,ce=0):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 wlit=max(1,mg(v))if v else 0
 if iX:
  chunks=[seq[i:i+iX]for i in range(0,n,iX)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ke=0;decoded=[];ok=True;pj=tuple(0 for _ in range(286))
 kA=tuple(0 for _ in range(30));pg=tuple(0 for _ in range(19))
 mN=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iX if iX else 0);m=len(chunk)
  eo=ga(set(chunk))
  sym_of={x:i for i,x in enumerate(eo)};raw=[]
  if jY=="stored":
   raw=[]
  elif jY=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jM(chunk,i,window,max_len,overlap,jl);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pb,_dn=jM(chunk,i+1,window,max_len,overlap,jl
      )
     if pb>=ell+1:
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
    ll_freq[cw(ell)[0]]+=1;dist_freq[bU(arg)[0]]+=1
  if jY!="stored":
   ll_freq[256]+=1
  if jY in("dynamic","static"):
   g3=br(ll_freq,list(range(286)),15)
   eq=br(dist_freq,list(range(30)),15)
  elif jY=="fixed":
   g3={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eq={x:5 for x in range(30)}
  else:
   g3={x:0 for x in range(286)};eq={x:0 for x in range(30)}
  rC=[g3[x]for x in range(286)]
  mw=[eq[x]for x in range(30)]
  if jY in("dynamic","static"):
   rle=lZ(rC+mw);q3=Counter(sym for sym,_t,_e in rle)
   gD=br(q3,list(range(19)),7)
   table=sum(gD[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jY=="fixed":
   rle=[];gD={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gD={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pj=tuple(rC);kA=tuple(mw)
   pg=tuple(gD[x]for x in range(19));mN=list(rle)
  lI=0;lg=0;g7=0
  if jY=="stored":
   lI=m*wlit;ke+=lI
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lI,
    ke))
   element_bases.append(lI)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=g3[sym_of[arg]];lg+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cw(ell);dsym,_db,dextra=bU(arg)
     charge=(g3[lsym]+lextra+eq[dsym]+dextra);g7+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gJ=chunk[start:start+ell]
     for x in set(gJ):
      covering_counts[x]+=1
     for x in gJ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lI+=charge;ke+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ke))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pe=(0 if jY=="stored"else g3[256])
  if jY!="stored":
   ke+=pe
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pe,
    ke))
   element_bases.append(pe);counts["eob"]+=1
  if jY=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lI+pe))%8
  gzip_header=80+ce;trailer=64;fH=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fH=0
  g8=(gzip_header+block_header+fH+lI+
   pe+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=fH;split["tokens"]+=lI;split["eob"]+=pe
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lg+g7,lg,g7
   ,gzip_header,block_header,fH,lI,pe,padding,
   trailer,g8))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pj
  ,"dist_lengths":kA,"cl_lengths":pg,"rle":mN,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oe(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jl=False,jY="dynamic",container_mode="primary",
 iX=None,ce=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 wlit=max(1,mg(v))if v else 0
 if iX:
  chunks=[seq[i:i+iX]for i in range(0,n,iX)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ke=0;decoded=[];ok=True;pj=tuple(0 for _ in range(286))
 kA=tuple(0 for _ in range(30));pg=tuple(0 for _ in range(19))
 mN=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iX if iX else 0);m=len(chunk)
  eo=ga(set(chunk))
  sym_of={x:i for i,x in enumerate(eo)};raw=[]
  if jY=="stored":
   raw=[]
  elif jY=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jM(chunk,i,window,max_len,overlap,jl);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pb,_dn=jM(chunk,i+1,window,max_len,overlap,jl
      )
     if pb>=ell+1:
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
    ll_freq[cw(ell)[0]]+=1;dist_freq[bU(arg)[0]]+=1
  if jY!="stored":
   ll_freq[256]+=1
  if jY in("dynamic","static"):
   g3=br(ll_freq,list(range(286)),15)
   eq=br(dist_freq,list(range(30)),15)
  elif jY=="fixed":
   g3={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eq={x:5 for x in range(30)}
  else:
   g3={x:0 for x in range(286)};eq={x:0 for x in range(30)}
  rC=[g3[x]for x in range(286)]
  mw=[eq[x]for x in range(30)]
  if jY in("dynamic","static"):
   rle=lZ(rC+mw);q3=Counter(sym for sym,_t,_e in rle)
   gD=br(q3,list(range(19)),7)
   table=sum(gD[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jY=="fixed":
   rle=[];gD={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gD={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pj=tuple(rC);kA=tuple(mw)
   pg=tuple(gD[x]for x in range(19));mN=list(rle)
  lI=0;lg=0;g7=0
  if jY=="stored":
   lI=m*wlit;ke+=lI
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lI,
    ke))
   element_bases.append(lI)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=g3[sym_of[arg]];lg+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cw(ell);dsym,_db,dextra=bU(arg)
     charge=(g3[lsym]+lextra+eq[dsym]+dextra);g7+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gJ=chunk[start:start+ell]
     for x in set(gJ):
      covering_counts[x]+=1
     for x in gJ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lI+=charge;ke+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ke))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pe=(0 if jY=="stored"else g3[256])
  if jY!="stored":
   ke+=pe
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pe,
    ke))
   element_bases.append(pe);counts["eob"]+=1
  if jY=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lI+pe))%8
  zlib_header=16+ce;trailer=32;fH=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fH=0
  g8=(zlib_header+block_header+fH+lI+
   pe+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=fH;split["tokens"]+=lI;split["eob"]+=pe
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lg+g7,lg,g7
   ,zlib_header,block_header,fH,lI,pe,padding,
   trailer,g8))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pj
  ,"dist_lengths":kA,"cl_lengths":pg,"rle":mN,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def qO(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jl=False,jY="dynamic",container_mode="primary",
 iX=None,ce=0):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 wlit=max(1,mg(v))if v else 0
 if iX:
  chunks=[seq[i:i+iX]for i in range(0,n,iX)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 ke=0;decoded=[];ok=True;pj=tuple(0 for _ in range(286))
 kA=tuple(0 for _ in range(30));pg=tuple(0 for _ in range(19))
 mN=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iX if iX else 0);m=len(chunk)
  eo=ga(set(chunk))
  sym_of={x:i for i,x in enumerate(eo)};raw=[]
  if jY=="stored":
   raw=[]
  elif jY=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jM(chunk,i,window,max_len,overlap,jl);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pb,_dn=jM(chunk,i+1,window,max_len,overlap,jl
      )
     if pb>=ell+1:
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
    ll_freq[cw(ell)[0]]+=1;dist_freq[bU(arg)[0]]+=1
  if jY!="stored":
   ll_freq[256]+=1
  if jY in("dynamic","static"):
   g3=br(ll_freq,list(range(286)),15)
   eq=br(dist_freq,list(range(30)),15)
  elif jY=="fixed":
   g3={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eq={x:5 for x in range(30)}
  else:
   g3={x:0 for x in range(286)};eq={x:0 for x in range(30)}
  rC=[g3[x]for x in range(286)]
  mw=[eq[x]for x in range(30)]
  if jY in("dynamic","static"):
   rle=lZ(rC+mw);q3=Counter(sym for sym,_t,_e in rle)
   gD=br(q3,list(range(19)),7)
   table=sum(gD[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jY=="fixed":
   rle=[];gD={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gD={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pj=tuple(rC);kA=tuple(mw)
   pg=tuple(gD[x]for x in range(19));mN=list(rle)
  lI=0;lg=0;g7=0
  if jY=="stored":
   lI=m*wlit;ke+=lI
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lI,
    ke))
   element_bases.append(lI)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=g3[sym_of[arg]];lg+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cw(ell);dsym,_db,dextra=bU(arg)
     charge=(g3[lsym]+lextra+eq[dsym]+dextra);g7+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gJ=chunk[start:start+ell]
     for x in set(gJ):
      covering_counts[x]+=1
     for x in gJ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lI+=charge;ke+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ke))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pe=(0 if jY=="stored"else g3[256])
  if jY!="stored":
   ke+=pe
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pe,
    ke))
   element_bases.append(pe);counts["eob"]+=1
  if jY=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lI+pe))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=ce if mi==0 else 0;fH=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   fH=0
  g8=(local_header+central_directory+eocd+extra+block_header+
   fH+lI+pe+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=fH;split["tokens"]+=lI;split["eob"]+=pe
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lg+g7,lg,g7
   ,local_header,block_header,fH,lI,pe,padding,
   central_directory,eocd,extra,g8))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pj
  ,"dist_lengths":kA,"cl_lengths":pg,"rle":mN,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if jY=="stored"else 8)}
hH=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def hT(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(hH,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def e3(header):
 return sum(header)
def qC(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",ko=None):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if ko:
  chunks=[seq[i:i+ko]for i in range(0,n,ko)]or[[]]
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
 ff=0;iy=0
 if fmt in("pax","longname"):
  ff=1;iy=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 dq=0;e8=0;en=0;iM=0;dr=0
 ke=0;decoded=[];ok=True;gS=None;kB=0;p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   qz=m*wlit;data_bytes=dict_bytes+(qz+7)//8;data_bits=qz
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  gA=((data_bytes+511)//512)*512 if data_bytes else 0
  me=gA-data_bytes
  hdr=hT(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   gS=hdr;kB=data_bytes
  iM+=4096;dr+=8*gA;dq+=data_bits
  e8+=byte_pad;en+=me;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=gA//512
  nA.append((ei,m,fmt,data_mode,m,4096,8*gA,8*me+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   ke+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 pd=8*512*end_blocks
 subtotal_bytes=512*ff+(512 if ff else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in nA)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 i3=8*record_bytes;kr=8*iy;mJ=len(chunks)
 split={"header_name":800*mJ,"header_rest":3296*mJ,
  "extra_entry":kr,"data_bits":dq,"dictionary":8*
  dict_bytes*mJ if data_mode=="dictionary"else 0,"byte_padding":
  e8,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in nA)),"end_blocks":pd,"record_padding":
  i3}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dq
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
 checksum=e3(gS)if gS else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":mJ,
  "chunk_size":ko or 0,"window":blocking,"per_chunk":tuple(
  nA),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dr,"packed_bytes":
  dr//8,"metadata":{"bytes":total_bytes,"pack":mJ,
  "unpack":end_blocks,"files":mJ+ff,"name_bytes":len(
  name)},"lit_bits":dq,"rep_bits":e8,"exp_bits":
  split["block_padding"],"uncomp_bits":i3,"files":mJ+
  ff,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":kB,
  "data_blocks_bytes":((kB+511)//512)*512 if kB else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
fS=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def fW(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def lX(fmt,kL,pU):
 total=kL+pU+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def d7(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def mr(seq,fmt="newc",trailer=True,archive_block=512,ns=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 ko=None):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if ko:
  chunks=[seq[i:i+ko]for i in range(0,n,ko)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  name=b"x"
 elif ns=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 dq=0;e8=0;ke=0;decoded=[];ok=True;p9=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 kC=();kB=0;iC=0;es=0;subtotal_bytes=0
 def iy(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def l6(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=iy(kind)
  hdr,_vals=fW(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=lX(fmt,len(hdr),len(ename));dpad=d7(fmt,len(edata))
  sn=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sn
  subtotal_bytes+=sn;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  l6(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  hdr,vals=fW(name,data_bytes,fmt=fmt,check=check)
  npad=lX(fmt,len(hdr),len(name));dpad=d7(fmt,data_bytes)
  if ei==0:
   kC=vals;kB=data_bytes;iC=check;es=dpad
  rG=6 if fmt!="binary"else 2;split["header_magic"]+=8*rG
  split["header_fields"]+=8*(len(hdr)-rG);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  iu=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=iu
  dq+=data_bits;e8+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nA.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 if extra_entry=="hardlink":
  l6("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=fW(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=lX(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  hW=(-subtotal_bytes)%archive_block
 else:
  hW=0
 split["archive_padding"]=8*hW;total=sum(split.values())
 hh=dq
 if container_mode=="data_only":
  total=hh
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
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mJ=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mJ,"chunk_size":ko or 0,"window":archive_block,
  "per_chunk":tuple(nA),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(kB+es),
  "packed_bytes":kB+es,"metadata":{"bytes":
  total_bytes,"pack":mJ,"unpack":1 if trailer else 0,"files":
  mJ+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dq,"rep_bits":e8,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  mJ+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":iC,"check_hex":"%08x"%iC,
  "data_bytes":kB,"data_padded_bytes":kB+es,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":hW,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":kC,
  "header_hex":tuple("%08x"%x for x in kC),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":nA[0][5]//8 if nA else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jq=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
lV=b"!<arch>\n";dI=b"!<thin>\n"
def jB(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def fU(data_bytes):
 return data_bytes%2
def qX(seq,fmt="primary",ns="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",ko=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if ko:
  chunks=[seq[i:i+ko]for i in range(0,n,ko)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="x/"
 elif ns=="no_slash":
  member_name="identifiers"
 elif ns=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 dq=0;e8=0;ke=0;decoded=[];ok=True;p9=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 kC=();fj=();kB=0;es=0;ku=()
 fg=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def l7(jk):
  nonlocal ku,fg
  hdr,vals,renders=jB("//",len(jk),mtime=mtime,uid=uid,
   gid=gid)
  dpad=fU(len(jk));sn=60+len(jk)+dpad
  split["extra_member"]+=8*sn;counts["extra_member"]+=1;ku=vals
  fg=renders
 if fmt=="gnu"or ns=="long":
  l7((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=jB("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;ku=vals
  fg=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
   name_field="#1/11";lD=data_bytes+11;split["extra_member"]+=88
   dpad=fU(lD)
  elif fmt=="gnu"or ns=="long":
   name_field="/0";lD=data_bytes;dpad=fU(data_bytes)
  else:
   name_field=member_name;lD=data_bytes;dpad=fU(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=jB(name_field,lD,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   kC=vals;fj=renders;kB=data_bytes;es=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dq+=data_bits
  e8+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  nA.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 total=sum(split.values());hh=0 if fmt=="thin"else dq
 if container_mode=="data_only":
  total=hh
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
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mJ=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mJ,"chunk_size":ko or 0,"window":68,"per_chunk":tuple(
  nA),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else kB)+
  es),"packed_bytes":(0 if fmt=="thin"else kB)+
  es,"metadata":{"bytes":total_bytes,"pack":mJ,
  "unpack":extra_n,"files":mJ+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dq,"rep_bits":e8,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":mJ+
  extra_n,"extra_n":extra_n,"archive_blocks":mJ+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":kB,"check_hex":str(
  kB).ljust(10),"data_bytes":kB,"data_padded_bytes":
  kB+es,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":es,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":kC,
  "header_hex":fj,"trailer_vals":ku,"trailer_hex":
  fg,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dQ=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
cU=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def l5(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def f9(value):
 return len(l5(value))
def jQ(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def jP(fields):
 size=len(fields);body=l5(size)+fields;crc=jQ(body)
 return crc.to_bytes(4,"little")+body,crc,size
def df(solid=False):
 fields=(l5(1)+l5(0)+l5(1 if solid else 0))
 return jP(fields)
def ed():
 fields=(l5(5)+l5(0)+l5(0))
 return jP(fields)
def de(name,data_bytes,qH=None):
 if qH is None:
  qH=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,qH,32,0,2,len(name_b))
 fields=b"".join(l5(x)for x in vals)+name_b;block,crc,size=jP(fields)
 renders=tuple(tuple(l5(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",f9(size)),("type",1),(
  "header_flags",1),("data_size",f9(data_bytes)),("file_flags",
  1),("unpacked_size",f9(qH)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",f9(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qd(seq,rar4=False,solid=False,extra_block=None,ns=
 "primary",container_mode="primary",data_mode="wlit",ko=None,
 fG=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if ko or fG:
  size=ko or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="x"
 elif ns=="long":
  member_name="a"*101
 elif ns=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 dq=0;e8=0;ke=0;decoded=[];ok=True;p9=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 iA={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*iA[extra_block];counts["extra_member"]+=1
 first={};sy=len(chunks)if fG else 1;nQ=7 if rar4 else 8
 k8=13 if rar4 else 8;split["signature"]+=8*nQ*sy
 split["main_header"]+=8*k8*sy;split["end_header"]+=64*sy
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  directory=ns=="directory";stored=0 if directory else data_bytes
  qH=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=de(member_name,stored,
   qH)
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
  dq+=data_bits;e8+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nA.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 total=sum(split.values())
 hh=0 if ns=="directory"else dq
 if container_mode=="data_only":
  total=hh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  mB=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in mB)
  for k in mB:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mJ=len(chunks);total_bytes=total//8
 main_block,main_crc,la=df(solid)
 mH,rk,mI=ed()
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mJ,"chunk_size":(ko or 4096)if(ko or
  fG)else 0,"window":51,"per_chunk":tuple(nA),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":mJ,"unpack":extra_n,
  "files":mJ+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dq,"rep_bits":e8,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":mJ+extra_n,"extra_n"
  :extra_n,"archive_blocks":mJ+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  l5(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+mJ+extra_n+(2*(sy-1)if fG else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,la,rk,mI),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,mI,rk),
  "trailer_hex":tuple(tuple(l5(x))for x in(5,0,0)),"magic":
  cU if rar4 else dQ,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dJ=tuple(b"MSCF")
def oA(value):
 return int(value).to_bytes(2,"little")
def oB(value):
 return int(value).to_bytes(4,"little")
def oT(seq,fK=0,reserved_area=False,nC=False,
 set_id=0,mY=0,ns="primary",container_mode="primary",
 data_mode="wlit",ko=None,iF=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko or iF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="x"
 elif ns=="long":
  member_name="a"*101
 elif ns=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=ns=="directory";files=len(chunks)
 folders=files if iF else 1
 iy=12 if reserved_area else 24 if nC else 0
 extra_n=1 if reserved_area else 2 if nC else 0
 flags=0x0004 if reserved_area else 0x0003 if nC else 0
 coff_files=36+iy+8*folders;gC=16+len(member_name)+1
 data_start=coff_files+gC*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nA=[];j6=[];dq=0
 e8=0;ke=0;decoded=[];ok=True;p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dq+=data_bits;e8+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nA.append((ei,m,"cab",data_mode,m,8*gC,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 total_blocks=sum(r["blocks"]for r in j6)
 hu=sum(r["stored"]for r in j6)
 total_bytes=data_start+hu+8*total_blocks;folder_starts=[]
 cursor=data_start
 if iF:
  for row in j6:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bA=[r["blocks"]for r in j6]if iF else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if nC else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dq,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":e8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hh=0 if directory else dq
 if container_mode=="data_only":
  total=hh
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
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0]
 iD=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,mY,folder_starts[0],total_blocks,fK,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(oB(total_bytes)),tuple(oB(
  coff_files)),tuple(oB(folder_starts[0])),tuple(oA(
  total_blocks)),tuple(oA(fK)),tuple(oB(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(nA)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oB(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hu,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,iD,iD,first["blocks"]),
  "trailer_hex":(tuple(oB(0)),tuple(oA(iD)),tuple(
  oA(iD))),"magic":dJ,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":gC,
  "trailer_padded":8,"member_name":member_name,"end_magic":(fK
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bA),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
qR=(0x60,0xEA)
def oy(value):
 return int(value).to_bytes(2,"little")
def oz(value):
 return int(value).to_bytes(4,"little")
def ox(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def oN(seq,method=0,mO=None,extended=False,dm=0
 ,file_comment=0,ns="primary",container_mode="primary",data_mode=
 "wlit",ko=None):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="x"
 elif ns=="long":
  member_name="a"*101
 elif ns=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gm="identifiers.arj";directory=ns=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);k9={"volume":0x04,"chapter":0x08}.get(mO,0)
 file_flags=0x01 if mO=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if dm else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gm)+1+dm+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nA=[];j6=[];dq=0
 e8=0;ke=0;decoded=[];ok=True;p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dq+=data_bits;e8+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nA.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 hu=sum(r["stored"]for r in j6)
 total_bytes=main_block+files*file_block+hu+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gm),"main_name_nul":8
  ,"main_comment":8*dm,"main_comment_nul":8,"main_crc":32,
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
  directory else dq,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":e8,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hh=0 if directory else dq
 if container_mode=="data_only":
  total=hh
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
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0];archive_blocks=files+2
 k7=(oy(0xEA60)+oy(30)+bytes([30,11,1,2,k9,0,
  2,0])+oz(0)+oz(0)+oz(total_bytes)+oz(0)+
  oy(0)+oy(0)+bytes([0,0]))
 assert len(k7)==34
 main_crc=ox(k7+gm.encode()+b"\x00"+b"c"*
  dm+b"\x00")
 ky=(oy(0xEA60)+oy(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+oz(0)+oz(first["stored"])+
  oz(first["stored"])+oz(ox(first["payload"]))+oy
  (0)+oy(0x20)+oy(0))
 assert len(ky)==34
 file_crc=ox(ky+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,k9,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  ox(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(k7),tuple(gm.encode()),(0,),tuple(
  oz(main_crc)),tuple(ky),tuple(member_name.encode()),(0,),
  tuple(oz(file_crc)),tuple(oy(0xEA60)+oy(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(nA),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oz(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hu,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,k9,file_flags),"trailer_hex":(
  tuple(oy(0xEA60)),tuple(oy(0)),tuple(oz(main_crc))),
  "magic":qR,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,k9,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
hG="-lh0-"
def oF(value):
 return int(value).to_bytes(2,"little")
def oG(value):
 return int(value).to_bytes(4,"little")
def jL(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def eV(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def pB(seq,method="-lh0-",level=1,fe=None,ns=
 "primary",container_mode="primary",data_mode="wlit",ko=None):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="x"
 elif ns=="long":
  member_name="a"*101
 elif ns=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=ns=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=eV(fe)
 extra_n=1 if fe else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cg=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 j6=[];dq=0;e8=0;ke=0;decoded=[];ok=True
 p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dq+=data_bits;e8+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nA.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 hu=sum(r["stored"]for r in j6)
 total_bytes=files*header_block+hu+1;rt=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rt*files,"os_id":8*rt*files,"extended_size":16*rt*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dq,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":e8,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hh=0 if directory else dq
 if container_mode=="data_only":
  total=hh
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
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0];archive_blocks=files+1
 crc16=jL(first["payload"])
 body=(method.encode()+oG(first["stored"])+oG(first["stored"]
  )+oG(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(oF(crc16)+b"U"+oF(len(extended_data)))
 assert len(body)==cg;checksum=sum(body)%256
 lD=(oF(cg)if level==2 else bytes([
  cg]))
 header_bytes=(lD+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cg,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(lD),(checksum,),tuple(method.encode()),tuple(
  oG(first["stored"])),tuple(member_name.encode()),tuple(oF(
  crc16)),(0x55,)if level else(),tuple(oF(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(nA),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hu,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  oF(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
hC=2;hB=0x1A
def ov(value):
 return int(value).to_bytes(2,"little")
def ow(value):
 return int(value).to_bytes(4,"little")
def jC(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def oM(seq,method=2,ns="primary",container_mode="primary",
 data_mode="wlit",ko=None):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="x"
 elif ns=="long13":
  member_name="a"*13
 elif ns=="truncated":
  member_name=("a"*101)[:13]
 elif ns=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kx=member_name[:13];rR=13-len(kx)
 directory=ns=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nA=[];j6=[];dq=0
 e8=0;ke=0;decoded=[];ok=True;p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dq+=data_bits;e8+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nA.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 hu=sum(r["stored"]for r in j6)
 total_bytes=files*header_block+hu+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kx)*
  files,"nul_padding":8*rR*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dq,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":e8,
  "end_marker":16}
 total=sum(split.values());hh=0 if directory else dq
 if container_mode=="data_only":
  total=hh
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
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0];archive_blocks=files+1
 crc16=jC(first["payload"]);field=kx.encode()+bytes(rR)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+ow(first["stored"])+
  ov(0x0021)+ov(0)+ov(crc16)+ow(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kx,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kx),rR,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(ow(first["stored"
  ])),tuple(ov(0x0021)),tuple(ov(crc16)),tuple(ow(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(nA),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hu,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,rR,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(ov(crc16))),"magic":(
  0x1A,method),"namesize":len(kx),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kx),rR),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
hI=0;os=0xFDC4A7DC
def oJ(value):
 return int(value).to_bytes(2,"little")
def oK(value):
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
def jU(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qP(seq,method=0,ns="primary",container_mode="primary",
 data_mode="wlit",ko=None,dm=0,fc=0,
 sx=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="x"
 elif ns=="long13":
  member_name="a"*13
 elif ns=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kx=member_name[:13];rR=13-len(kx);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if dm else 0)+(1 if fc else 0)+(1 if
  sx else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nA=[];j6=[];dq=0
 e8=0;ke=0;decoded=[];ok=True;p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dq+=data_bits;e8+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nA.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 hu=sum(r["stored"]for r in j6)
 iy=dm+files*(fc+sx)
 total_bytes=archive_block_bytes+dm+files*header_block+iy\
  -dm+hu
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kx)*files,
  "nul_padding":8*rR*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  iy,"data_bits":0 if directory else dq,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":e8}
 total=sum(split.values());hh=0 if directory else dq
 gl=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 kn=tuple(k for k in split if k not in gl and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gl)
  for k in gl:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in kn)
  for k in kn:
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
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0];archive_blocks=files+1
 crc16=jT(first["payload"]);field=kx.encode()+bytes(rR)
 assert len(field)==13;first_offset=archive_block_bytes+dm;offsets=[]
 pos=first_offset
 for r in j6:
  offsets.append(pos);pos+=header_block+sx+fc+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=jT(first["payload"])
 crc32=jU(first["payload"])
 bx=archive_block_bytes if dm else 0
 ca=(offsets[0]+header_block+sx if fc else
  0)
 next_offset=offsets[1]if files>1 else 0
 e7=(oK(os)+oK(first_offset)+oK(0)+
  bytes([2,10])+oK(bx)+oJ(dm)+
  bytes(12)+bytes(2))
 assert len(e7)==34
 iu=(oK(os)+oK(next_offset)+oK(offsets[0
  ])+oJ(0x0021)+oJ(0)+oJ(crc16)+oK(first["stored"
  ])+oK(first["stored"])+bytes([2,10,deleted,0])+oK(
  ca)+oJ(fc)+field+bytes([sx,0])+
  oK(crc32)+bytes(1))
 assert len(iu)==header_block;header_bytes=e7+iu
 checksum=crc16
 header_vals=(os,first_offset,0,2,10,bx,
  dm,12,os,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,ca,
  fc,kx,sx,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kx),rR,13,method)
 header_hex=(tuple(oK(os)),tuple(oK(first_offset)),
  tuple(oK(0)),(2,),(10,),tuple(oK(bx)),
  tuple(oJ(dm)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (oK(os)),tuple(oK(next_offset)),tuple(oK(
  offsets[0])),tuple(oJ(0x0021)),tuple(oJ(0)),tuple(oJ(
  crc16)),tuple(oK(first["stored"])),tuple(oK(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(oK(ca)),tuple(
  oJ(fc)),tuple(field),(sx,),(0,),tuple(oK(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(nA),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,rR,files)
  ,"trailer_hex":((0,),tuple(field),tuple(oJ(crc16))),"magic":(
  os,),"namesize":len(kx),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kx),rR),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jw=b"PACK"
def oH(value):
 return int(value).to_bytes(4,"little")
def p7(seq,ns="primary",container_mode="primary",data_mode=
 "wlit",ko=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="x"
 elif ns=="long56":
  member_name="a"*56
 elif ns=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kx=member_name[:56];rR=56-len(kx);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 j6=[];dq=0;e8=0;ke=0;decoded=[];ok=True
 p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dq+=data_bits;e8+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nA.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 hu=sum(r["stored"]for r in j6);iy=0
 total_bytes=archive_block_bytes+hu+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kx)*files,"nul_padding":8*rR*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dq,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":e8}
 total=sum(split.values());hh=dq
 gl=("magic","directory_offset","directory_length")
 kn=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gl)
  for k in gl:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kn)
  for k in kn:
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
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0];archive_blocks=files+1
 field=kx.encode()+bytes(rR);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in j6:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in j6:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 e7=(jw+oH(dir_offset)+oH(dir_length))
 assert len(e7)==12
 iu=(field+oH(offsets[0])+oH(first["stored"]))
 assert len(iu)==header_block;header_bytes=e7+iu
 header_vals=("PACK",dir_offset,dir_length,kx,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kx),rR,56,0,layout,data_mode)
 header_hex=(tuple(jw),tuple(oH(dir_offset)),tuple(oH
  (dir_length)),tuple(field),tuple(oH(offsets[0])),tuple(oH(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(nA),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rR,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kx),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kx),rR),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
jy=b"PWAD"
def oI(value):
 return int(value).to_bytes(4,"little")
def qJ(seq,ns="primary",k6="primary",container_mode=
 "primary",data_mode="wlit",ko=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="X"
 elif ns=="lower":
  member_name="identifi"
 elif ns=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kx=member_name[:8];rR=8-len(kx)
 magic=b"IWAD"if k6=="iwad"else jy;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 j6=[];dq=0;e8=0;ke=0;decoded=[];ok=True
 p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dq+=data_bits;e8+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nA.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 hu=sum(r["stored"]for r in j6);iy=0
 total_bytes=archive_block_bytes+hu+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kx)*files,"nul_padding":8*
  rR*files,"extra_entry":0,"data_bits":dq,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  e8}
 total=sum(split.values());hh=dq
 gl=("magic","numlumps","infotableofs")
 kn=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gl)
  for k in gl:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kn)
  for k in kn:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0];archive_blocks=files+1
 field=kx.encode()+bytes(rR);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in j6:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in j6:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 e7=(magic+oI(files)+oI(dir_offset))
 assert len(e7)==12
 iu=(oI(offsets[0])+oI(first["stored"])+field)
 assert len(iu)==header_block;header_bytes=e7+iu
 header_vals=(magic.decode(),files,dir_offset,kx,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kx),rR,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(oI(files)),tuple(oI(
  dir_offset)),tuple(oI(offsets[0])),tuple(oI(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(nA),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rR,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kx),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kx),rR),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dL=b"KenSilverman"
def oC(value):
 return int(value).to_bytes(4,"little")
def pn(seq,ns="primary",qw="primary",container_mode=
 "primary",data_mode="wlit",ko=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="X.DAT"
 elif ns=="lower":
  member_name="identifi.dat"
 elif ns=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kx=member_name[:12];rR=12-len(kx)
 signature=b"kensilverman"if qw=="lower_sig"else dL;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 j6=[];dq=0;e8=0;ke=0;decoded=[];ok=True
 p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dq+=data_bits;e8+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nA.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 hu=sum(r["stored"]for r in j6);iy=0
 total_bytes=archive_block_bytes+hu+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kx)*files
  ,"nul_padding":8*rR*files,"size":32*files,"extra_entry":0,
  "data_bits":dq,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":e8}
 total=sum(split.values());hh=dq
 gl=("signature","numfiles");kn=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gl)
  for k in gl:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kn)
  for k in kn:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0];archive_blocks=files+1
 field=kx.encode()+bytes(rR);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in j6:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in j6:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 e7=(signature+oC(files));assert len(e7)==16
 iu=(field+oC(first["stored"]));assert len(iu)==header_block
 header_bytes=e7+iu
 header_vals=(signature.decode(),files,dir_offset,kx,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kx),rR,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oC(files)),tuple(oC(
  dir_offset)),tuple(field),tuple(oC(first["stored"])),tuple(
  oC(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(nA),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rR,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kx),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kx),rR),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dN=b"DHF"
def oD(value):
 return int(value).to_bytes(4,"little")
def pq(seq,ns="primary",qw="primary",container_mode=
 "primary",data_mode="wlit",ko=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 size=ko
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ns=="short":
  member_name="X.DAT"
 elif ns=="lower":
  member_name="identifiers.d"
 elif ns=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kx=member_name[:13];rR=13-len(kx)
 signature=b"dhf"if qw=="lower_sig"else dN;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nA=[]
 j6=[];dq=0;e8=0;ke=0;decoded=[];ok=True
 p9=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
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
  j6.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dq+=data_bits;e8+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nA.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
   elements.append((len(elements)+1,ei,"literal",p9+t+1,1,(x,index[
    x]),charge,ke))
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
  p9+=m
 hu=sum(r["stored"]for r in j6);iy=0
 total_bytes=archive_block_bytes+hu+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kx)*files
  ,"nul_padding":8*rR*files,"size":32*files,"extra_entry":0,
  "data_bits":dq,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":e8}
 total=sum(split.values());hh=dq
 gl=("signature","numfiles");kn=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gl)
  for k in gl:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kn)
  for k in kn:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j6[0];archive_blocks=files+1
 field=kx.encode()+bytes(rR);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in j6:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in j6:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 e7=(signature+oD(files));assert len(e7)==7
 iu=(field+oD(first["stored"]));assert len(iu)==header_block
 header_bytes=e7+iu
 header_vals=(signature.decode(),files,dir_offset,kx,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kx),rR,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oD(files)),tuple(oD(
  dir_offset)),tuple(field),tuple(oD(first["stored"])),tuple(
  oD(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(nA),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hu,"packed_bytes":hu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dq,"rep_bits":
  e8,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rR,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kx),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kx),rR),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
hF=b"(This file must be converted with BinHex 4.0)"
eM=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(eM)==64;assert len(hF)==45
def jH(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def c6(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def f1(data):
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
def jI(data,qp):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qp and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pr(seq,hY="primary",line_mode="lf",wrap=64,ns=
 "primary",n1="primary",fC="empty",qo="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if ns=="short":
  member_name="X.DAT"
 elif ns=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 n0="BINA"if n1=="bina_muse"else"TEXT"
 q7="MUSE"if n1=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qi=payload if fC=="copy"else b"";name_bytes=member_name.encode()
 kM=(bytes([len(name_bytes)])+name_bytes+bytes([0])+n0.
  encode()+q7.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qi).to_bytes(4,"big"))
 kI=jH(kM);o4=jH(payload)
 hm=jH(qi);header=kM+kI.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+o4.to_bytes(2,"big")+qi+hm.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=kM+payload+qi
 else:
  binary=(header+payload+o4.to_bytes(2,"big")+qi+hm
   .to_bytes(2,"big"))
 gx=len(binary)
 if qo=="run":
  rle,escaped=f1(binary)
 else:
  rle,escaped=c6(binary)
 nL=len(rle);encoded_chars=(8*nL+5)//6
 p6=encoded_chars*6-8*nL
 acc=int.from_bytes(rle,"big")<<p6 if nL else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(eM[(acc>>shift)&63])
 rj="".join(chars).encode();assert len(rj)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rj[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 kU=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=hF
 if hY in("no_banner","banner_excluded"):
  hZ=b"";hX=0;el=0
 elif hY=="banner_no_lf":
  hZ=banner;hX=8*len(banner);el=0
 else:
  hZ=banner+eol;hX=8*len(banner);el=8*len(eol)
 if hY=="colons_lfs_excluded":
  text=banner+rj
  split={"banner":hX,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(hZ+b":"+body+b":"+eol)
  split={"banner":hX,"banner_lf":el,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*kU,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if hY not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if hY=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif hY=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if hY!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rj:
   ok=False
  rev={c:i for i,c in enumerate(eM)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if p6 and value&((1<<p6)-1):
   ok=False
  qn=(value>>p6).to_bytes(nL,"big")if nL else b""
  if qn!=rle:
   ok=False
  ib=jI(qn,qo=="run")
  if ib!=binary:
   ok=False
  if container_mode=="no_header":
   fork=ib[:data_bytes]if ib else b""
   rest=ib[data_bytes:]if ib else b""
   if len(rest)!=4+len(qi):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=o4:
    ok=False
   elif rest[2:2+len(qi)]!=qi:
    ok=False
   elif int.from_bytes(rest[2+len(qi):],"big")!=hm:
    ok=False
  elif container_mode=="no_crcs":
   fork=ib[len(kM):len(kM)+data_bytes]if ib else b""
   if ib[:len(kM)]!=kM:
    ok=False
  else:
   if ib[:len(header)]!=header:
    ok=False
   fork=ib[len(header):len(header)+data_bytes]if ib else b""
   tail=ib[len(header)+data_bytes:]if ib else b""
   if len(tail)!=4+len(qi):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=o4:
    ok=False
   elif tail[2:2+len(qi)]!=qi:
    ok=False
   elif int.from_bytes(tail[2+len(qi):],"big")!=hm:
    ok=False
   if jH(kM)!=kI:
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
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(hF.decode(),member_name,0,n0,q7,0,
  data_bytes,len(qi),kI,o4,hm,gx,
  nL,escaped,encoded_chars,kU,p6,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(n0.encode()),tuple(q7.
  encode()),tuple(kI.to_bytes(2,"big")),tuple(o4.to_bytes(2
  ,"big")),tuple(hm.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qi)),("encoded_chars",encoded_chars),("lines"
  ,kU))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":nA,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*nL,"packed_bytes":nL,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":iM,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gx,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gx,"archive_pad_bytes":p6,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(kI,o4,
  hm,escaped),"trailer_hex":(tuple(kI.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(hF.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  kU,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rj}
def b6(data,oc):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oc=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def b5(chars,oc):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oc=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qI(seq,nB="644",ns="primary",line_mode="lf",
 oc="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if ns=="short":
  member_name="X.DAT"
 elif ns=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nB;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iO=f"begin {perm} {member_name}";iN=iO.encode()+eol
 ob=b"`"if oc=="backtick"else b" ";zero_line=ob+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lj=len(chunks);fb=[];mQ=0;space_count=0;kg=[]
 for chunk in chunks:
  enc,pad,spaces=b6(chunk,oc);mQ+=pad
  space_count+=spaces;fb.append(enc)
  if container_mode=="length_excluded":
   kg.append(enc)
  else:
   kg.append(bytes([32+len(chunk)])+enc)
 rj=b"".join(fb);encoded_chars=len(rj)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 pV=container_mode in("no_header_end","header_end_excluded")
 kE=b""if pV else iN;kF=b""if pV else end_line
 body=b"".join(line+eol for line in kg)
 text=kE+body+zero_line+kF
 split={"header":0 if pV else 8*len(iO),"header_lf":0 if
  pV else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lj,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lj,"zero_line":8*len(zero_line),
  "end_line":0 if pV else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hg=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=ob:
    length=raw[0]-32;ri=4*((length+2)//3)
    j4=b5(raw[1:1+ri],oc)
    if j4 is None or length<1:
     ok=False
     break
    parts.append(j4[:length]);raw=raw[1+ri:]
   if raw!=ob:
    ok=False
   hg=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=ob:
    ok=False;dp=lines
   else:
    dp=lines[:-1]
   if len(dp)!=lj:
    ok=False
   parts=[]
   for line in dp:
    if container_mode=="length_excluded":
     j4=b5(line,oc)
     if j4 is None:
      ok=False;j4=b""
     parts.append(j4)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     j4=b5(line[1:],oc)
     if j4 is None:
      ok=False;j4=b""
     parts.append(j4[:length])
   hg=b"".join(parts)
   if container_mode=="length_excluded":
    hg=hg[:data_bytes]
  if hg!=payload:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"uue",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,int(perm),oc,chunk_size,
  data_bytes,lj,len(iN),encoded_chars,mQ,byte_pad
  ,len(text),lj,lj,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iO.encode()),tuple(ob),tuple(b"end"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("chunks",
  lj),("encoded_chars",encoded_chars),("length_chars",lj)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nA,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mQ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mQ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mQ,"archive_pad_bytes":mQ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lj,encoded_chars,mQ,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"crc32":0,
  "archive_block_bytes":len(iN)+len(zero_line)+len(end_line),
  "dir_offset":len(iN),"dir_length":lj,"offsets":(len(
  iN),),"header_bytes":iN,"uue_text":text,"uue_data":
  payload,"uue_encoded":rj}
fP=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def b8(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jp=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jp+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(fP[group])
 return bytes(out),pad,jp
def b7(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in fP:
    group=fP.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qL(seq,nB="644",ns="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if ns=="short":
  member_name="X.DAT"
 elif ns=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nB;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iO=f"begin {perm} {member_name}";iN=iO.encode()+eol
 ob=b" "if alphabet_mode=="uue"else b"+";zero_line=ob+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lj=len(chunks);fb=[];mQ=0;zero_count=0;kg=[]
 for chunk in chunks:
  enc,pad,zeros=b8(chunk,alphabet_mode);mQ+=pad
  zero_count+=zeros;fb.append(enc)
  if container_mode=="length_excluded":
   kg.append(enc)
  else:
   if alphabet_mode=="uue":
    iS=bytes([32+len(chunk)])
   else:
    iS=fP[len(chunk):len(chunk)+1]
   kg.append(iS+enc)
 rj=b"".join(fb);encoded_chars=len(rj)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 pV=container_mode in("no_header_end","header_end_excluded")
 kE=b""if pV else iN;kF=b""if pV else end_line
 body=b"".join(line+eol for line in kg)
 text=kE+body+zero_line+kF
 split={"header":0 if pV else 8*len(iO),"header_lf":0 if
  pV else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lj,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lj,"zero_line":8*len(zero_line),
  "end_line":0 if pV else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hg=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=ob:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in fP:
     length=fP.index(raw[0])
    else:
     length= -1
    ri=4*((length+2)//3)
    j4=b7(raw[1:1+ri],alphabet_mode)
    if j4 is None or length<1:
     ok=False
     break
    parts.append(j4[:length]);raw=raw[1+ri:]
   if raw!=ob:
    ok=False
   hg=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=ob:
    ok=False;dp=lines
   else:
    dp=lines[:-1]
   if len(dp)!=lj:
    ok=False
   parts=[]
   for line in dp:
    if container_mode=="length_excluded":
     j4=b7(line,alphabet_mode)
     if j4 is None:
      ok=False;j4=b""
     parts.append(j4)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in fP:
      length=fP.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     j4=b7(line[1:],alphabet_mode)
     if j4 is None:
      ok=False;j4=b""
     parts.append(j4[:length])
   hg=b"".join(parts)
   if container_mode=="length_excluded":
    hg=hg[:data_bytes]
  if hg!=payload:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"xxe",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lj,len(iN),encoded_chars,mQ,byte_pad
  ,len(text),lj,lj,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iO.encode()),tuple(ob),tuple(b"end"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("chunks",
  lj),("encoded_chars",encoded_chars),("length_chars",lj)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nA,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mQ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mQ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mQ,"archive_pad_bytes":mQ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lj,encoded_chars,mQ,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"crc32":0,
  "archive_block_bytes":len(iN)+len(zero_line)+len(end_line),
  "dir_offset":len(iN),"dir_length":lj,"offsets":(len(
  iN),),"header_bytes":iN,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rj,"xxe_alphabet":fP}
def gk(payload,line_size,iw,container_mode):
 o0={0,10,13,61}
 if iw=="tab":
  o0=o0|{9}
 emitted=bytearray();n3=0;rn=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;oO=len(emitted)%line_size==0
  kV=(oO and c in(32,46)and iw!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);n3+=1
  elif c in o0 or kV:
   emitted.append(61);emitted.append((c+64)%256);rn+=1
   if kV and c not in o0:
    line_start_escapes+=1
  else:
   emitted.append(c);n3+=1
 return(bytes(emitted),n3,rn,line_start_escapes)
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
def n9(seq,line_size=128,ns="primary",line_mode="crlf",
 iw="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=ga(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mg(v))if v else 0
 if ns=="short":
  member_name="X.DAT"
 elif ns=="lower":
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
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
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
  iO=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  iO=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 iH=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  iH+=f" pcrc32={crc32:08x}"
 iN=iO.encode()+eol;iG=iH.encode()+eol
 emitted,n3,rn,line_start_escapes=gk(payload,
  line_size,iw,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"unescaped_bytes":8*n3,
  "escape_introducers":8*(rn-line_start_escapes),"escaped_bytes":8*(
  rn-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*nu,"footer":0 if pV else 8
  *len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   if f"size={data_bytes}"not in iO:
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   if f"crc32={crc32:08x}"not in iH:
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;nI=len(emitted)
   while nI>0:
    take=min(line_size,nI);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);nI-=take
   if pos!=len(raw):
    ok=False
   gQ=b"".join(parts)
  elif not eol:
   gQ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gQ=b"".join(rows)
  if gQ!=emitted:
   ok=False
  hg=bk(gQ,container_mode)
  if hg is None:
   ok=False;hg=b""
  if hg!=payload:
   ok=False
  if binascii.crc32(hg)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"yenc",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,iw,line_size,
  data_bytes,nu,len(iN),len(emitted),rn,byte_pad,len
  (text),n3,nu,len(emitted),len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"=yend"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("emitted_bytes",len(emitted)),("escape_count",rn),(
  "text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rn,"archive_pad_bytes":rn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(emitted),rn,
  line_start_escapes),"trailer_hex":(tuple(iG),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(iN),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(iN),
  "main_block":len(iN),"file_block":len(iN),"crc32":
  crc32,"archive_block_bytes":len(iN)+len(iG),
  "dir_offset":len(iN),"dir_length":nu,"offsets":(len(
  iN),),"header_bytes":iN,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oo=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
op=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def dX(payload,alphabet_mode,hf,container_mode):
 alphabet=op if alphabet_mode=="urlsafe"else oo;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kf=len(chars);lt=(-kf)%4
 if hf=="none"or container_mode=="padding_excluded":
  nx=0
 else:
  nx=lt
 rj=("".join(chars)+"="*nx).encode()
 return rj,kf,nx
def aW(rj,alphabet_mode):
 alphabet=op if alphabet_mode=="urlsafe"else oo
 try:
  text=rj.decode("ascii")
 except Exception:
  return None
 qy=text.rstrip("=");nx=len(text)-len(qy)
 if nx>2 or"="in qy:
  return None
 if nx and len(text)%4:
  return None
 if len(qy)%4==1:
  return None
 if any(c not in alphabet for c in qy):
  return None
 padded=qy+"="*((-len(qy))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def h7(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,nx=dX(payload,alphabet_mode,
  hf,container_mode)
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"encoded_data_chars":8*kf,
  "padding_chars":8*nx,"encoded_line_crlfs":8*len(eol)*nu,
  "footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=aW(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"base64",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,len(rj),len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("padding_count",nx),(
  "text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"base64_text":text,"base64_data":payload,"base64_encoded":
  rj}
om=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oj=("0123456789ABCDEFGHIJKLMNOPQRSTUV");lW={0:0,1:2,2:4,3:5,4:7,5:8}
ol={0:0,2:6,4:4,5:3,7:1}
def dT(payload,alphabet_mode,hf,container_mode):
 alphabet=oj if alphabet_mode=="hex"else om;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=lW[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kf=len(chars);lt=(-kf)%8
 if hf=="none"or container_mode=="padding_excluded":
  nx=0
 else:
  nx=lt
 rj=("".join(chars)+"="*nx).encode()
 return rj,kf,nx
def aS(rj,alphabet_mode):
 alphabet=oj if alphabet_mode=="hex"else om
 try:
  text=rj.decode("ascii").upper()
 except Exception:
  return None
 qy=text.rstrip("=");nx=len(text)-len(qy)
 if"="in qy:
  return None
 rem=len(qy)%8
 if rem not in ol:
  return None
 if nx and(len(text)%8 or nx!=ol[rem]):
  return None
 if any(c not in alphabet for c in qy):
  return None
 padded=qy+"="*((-len(qy))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def h3(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,nx=dT(payload,alphabet_mode,
  hf,container_mode)
 if label_mode=="lower_encoded":
  rj=rj.lower()
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"encoded_data_chars":8*kf,
  "padding_chars":8*nx,"encoded_line_crlfs":8*len(eol)*nu,
  "footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=aS(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"base32",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,len(rj),len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("padding_count",nx),(
  "text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"base32_text":text,"base32_data":payload,"base32_encoded":
  rj}
_B16="0123456789ABCDEF";jr="0123456789abcdef"
def dS(payload,alphabet_mode,hf,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rj="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rj=" ".join(pairs)
 elif alphabet_mode=="colon":
  rj=":".join(pairs)
 elif alphabet_mode=="0x":
  rj="".join("0x"+p for p in pairs)
 else:
  rj="".join(pairs)
 raw=rj.encode()
 return raw,len(raw),0
def aR(rj,alphabet_mode):
 try:
  text=rj.decode("ascii")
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
 alphabet=jr if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def h0(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,nx=dS(payload,alphabet_mode,
  hf,container_mode)
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"encoded_data_chars":8*kf,
  "padding_chars":8*nx,"encoded_line_crlfs":8*len(eol)*nu,
  "footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=aR(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"base16",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,len(rj),len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("padding_count",nx),(
  "text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"base16_text":text,"base16_data":payload,"base16_encoded":
  rj}
def dZ(payload,alphabet_mode):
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
def dY(payload,alphabet_mode,hf,container_mode):
 groups=dZ(payload,alphabet_mode)
 if alphabet_mode=="space":
  rj=b" ".join(groups)
 else:
  rj=b"".join(groups)
 return rj,len(rj),0
def aX(rj,alphabet_mode):
 try:
  text=rj.decode("ascii")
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
   if dZ(raw,"primary")[0].decode()!=group:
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
def h8(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  iO="<~";iH="~>"
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,nx=dY(payload,alphabet_mode,
  hf,container_mode)
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"encoded_data_chars":8*kf,
  "padding_chars":8*nx,"encoded_line_crlfs":8*len(eol)*nu,
  "footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=aX(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"base85",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,len(rj),len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("padding_count",nx),(
  "text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"base85_text":text,"base85_data":payload,"base85_encoded":
  rj}
on=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
hD=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
hE=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cq(alphabet_mode):
 if alphabet_mode=="flickr":
  return hD
 if alphabet_mode=="ripple":
  return hE
 return on
def dV(payload,alphabet_mode,hf,container_mode):
 alpha=cq(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jh="".join(reversed(digits));rj=alpha[0]*zeros+jh
 if alphabet_mode=="space":
  groups=[rj[i:i+8]for i in range(0,len(rj),8)];rj=" ".join(groups)
 raw=rj.encode()
 return raw,len(raw)-zeros,zeros
def aU(rj,alphabet_mode):
 try:
  text=rj.decode("ascii")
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
 alpha=cq(alphabet_mode)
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
def h5(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,nx=dV(payload,alphabet_mode,
  hf,container_mode)
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"encoded_data_chars":8*kf,
  "padding_chars":8*nx,"encoded_line_crlfs":8*len(eol)*nu,
  "footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=aU(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"base58",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,len(rj),len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("padding_count",nx),(
  "text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"base58_text":text,"base58_data":payload,"base58_encoded":
  rj}
fR=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
jv=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
ju=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cr(alphabet_mode):
 if alphabet_mode=="upper":
  return jv
 if alphabet_mode=="lower":
  return ju
 return fR
def dW(payload,alphabet_mode,hf,container_mode):
 alpha=cr(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jh="".join(reversed(digits));rj=alpha[0]*zeros+jh
 if alphabet_mode=="space":
  groups=[rj[i:i+8]for i in range(0,len(rj),8)];rj=" ".join(groups)
 raw=rj.encode()
 return raw,len(raw)-zeros,zeros
def aV(rj,alphabet_mode):
 try:
  text=rj.decode("ascii")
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
def h6(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,nx=dW(payload,alphabet_mode,
  hf,container_mode)
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"encoded_data_chars":8*kf,
  "padding_chars":8*nx,"encoded_line_crlfs":8*len(eol)*nu,
  "footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=aV(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"base62",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,len(rj),len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("padding_count",nx),(
  "text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"base62_text":text,"base62_data":payload,"base62_encoded":
  rj}
jt=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def dU(payload,alphabet_mode,hf,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jt[d]for d in digits);i+=2
 kG=len(chars);hr=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jt[d]for d in digits);hr=2
 rj="".join(chars)
 if alphabet_mode=="space":
  groups=[rj[j:j+8]for j in range(0,len(rj),8)];rj=" ".join(groups)
  if groups:
   kG+=len(groups)-1
 raw=rj.encode()
 return raw,kG,hr
def aT(rj,alphabet_mode):
 try:
  text=rj.decode("ascii")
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
 if any(c not in jt for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jt.index(c)for c in text];raw=bytearray()
 pm=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pm,3):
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
def h4(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,nx=dU(payload,alphabet_mode,
  hf,container_mode)
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"full_pair_chars":8*kf,
  "final_single_byte_chars":8*nx,"encoded_line_crlfs":8*len(eol)*
  nu,"footer":0 if pV else 8*len(iH),"footer_crlf":
  0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=aT(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"base45",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,rj.count(b" "),len(iG),len
  (iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("final_single_byte_chars",
  nx),("space_chars",rj.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"base45_text":text,"space_chars":rj.count(b" "),
  "base45_data":payload,"base45_encoded":rj}
jz=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def hU(payload,alphabet_mode,hf,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 nx=(-len(data))%4;padded=data+bytes(nx);chars=[]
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
  chars.extend(jz[d]for d in digits)
 rj="".join(chars)
 if alphabet_mode=="space":
  groups=[rj[j:j+8]for j in range(0,len(rj),8)];rj=" ".join(groups)
 raw=rj.encode()
 return raw,len(raw),nx
def bw(rj,alphabet_mode):
 try:
  text=rj.decode("ascii")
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
 if any(c not in jz for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[jz.index(c)for c in text];raw=bytearray()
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
def qN(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,nx=hU(payload,alphabet_mode,
  hf,container_mode)
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"encoded_chars":8*kf,
  "encoded_line_crlfs":8*len(eol)*nu,"footer":0 if pV else 8
  *len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=bw(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)<kp:
   ok=False
  if any(hg[kp:]):
   ok=False
  hg=hg[:kp]
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"z85",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,rj.count(b" "),len(iG),len
  (iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("zero_pad_bytes",nx),
  ("space_chars",rj.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"z85_text":text,"space_chars":rj.count(b" "),
  "z85_data":payload,"z85_encoded":rj}
eK=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def eN(mode):
 if mode=="rev_alpha":
  return eK[::-1]
 return eK
def bD(data,mode):
 alpha=eN(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def d0(payload,alphabet_mode,hf,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rj,stats=bD(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rj[j:j+8]for j in range(0,len(rj),8)];rj=" ".join(groups)
 raw=rj.encode()
 return raw,len(raw),stats
def aY(rj,alphabet_mode):
 try:
  text=rj.decode("ascii")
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
 alpha=eN(alphabet_mode)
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
 back=bytes(raw);again,_stats=bD(back,alphabet_mode)
 if again!=text:
  return None
 return back
def h9(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats=d0(payload,alphabet_mode,
  hf,container_mode)
 (q0,q1,pair_count,final_n,final_b,nx)=stats
 if line_size:
  lines=[rj[i:i+line_size]for i in range(0,len(rj),line_size)]
 else:
  lines=[rj]if rj else[]
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=b"".join(line+eol for line in lines)
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"encoded_chars":8*kf,
  "encoded_line_crlfs":8*len(eol)*nu,"footer":0 if pV else 8
  *len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  if not eol:
   gR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nu:
    ok=False
   gR=b"".join(rows)
  if gR!=rj:
   ok=False
  hg=aY(gR,alphabet_mode)
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"base91",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),len(rj),nx,byte_pad,
  len(text),kf,nu,rj.count(b" "),len(iG),len
  (iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",len(rj)),("final_flush_chars",
  nx),("space_chars",rj.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",q0),("chunk14_count",q1),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,len(rj),nx,kf)
  ,"trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"base91_text":text,"space_chars":rj.count(b" "),
  "base91_data":payload,"base91_encoded":rj}
def hQ(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=hQ(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def l4(data,i,cur,limit,mode):
 b=data[i];ln=hQ(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def ec(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=l4(data,i,len(cur),limit,mode)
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
def jO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ec(data,alphabet_mode,line_size,eol)
def da(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(m6):
   return None
  oX=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    q5=row[:-1]
   else:
    q5=row
   if q5[-1:]in(b" ",b"\t"):
    return None
   oX.append(q5)
 else:
  oX=[];pos=0
  for j,ln in enumerate(m6):
   q5=body[pos:pos+ln]
   if len(q5)!=ln:
    return None
   pos+=ln
   if j<len(m6)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if q5[-1:]in(b" ",b"\t"):
    return None
   oX.append(q5)
  if pos!=len(body):
   return None
 if[len(c)for c in oX]!=m6:
  return None
 text=b"".join(oX)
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
 back=bytes(out);again,_c,_s,_l=ec(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def r1(seq,line_size=76,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=jO(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"literal_chars":8*m8,"escaped_triplets"
  :24*mK,"literal_space_tab":8*iU,"escaped_space_tab":24*
  ix,"soft_breaks":8*nx,"soft_break_crlfs":8*len(eol)*
  nx,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pV
  else 8*len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=da(gR,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"qp",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("soft_breaks",nx),(
  "literal_space_tab",iU),("text_bytes",len(text)),(
  "literal_count",m8),("escaped_count",mK),(
  "escaped_space_tab",ix),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"qp_text":text,"space_chars":iU,"qp_data":payload,
  "qp_encoded":rj}
jx=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
oq=set(b"!$&'()*+,;=")
def f5(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jx:
  return True
 if mode=="subdelims"and byte in oq:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def jN(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if f5(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def c9(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=jN(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 nx=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],nx,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c9(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(m6):
   return None
  oX=rows
 else:
  oX=[];pos=0
  for ln in m6:
   q5=body[pos:pos+ln]
   if len(q5)!=ln:
    return None
   pos+=ln;oX.append(q5)
  if pos!=len(body):
   return None
 if[len(c)for c in oX]!=m6:
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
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
  elif f5(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=c9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p8(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=hP(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"literal_chars":8*m8,"percent_triplets"
  :24*mK,"line_crlfs":8*len(eol)*nx,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if pV else 8*len(iH),
  "footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=cz(gR,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1)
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"pct",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "space_count",iU),("text_bytes",len(text)),("literal_count",
  m8),("escaped_count",mK),("plus_count",ix),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"pct_text":text,"space_chars":iU,"pct_data":
  payload,"pct_encoded":rj}
def f8(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def f7(data,mode):
 offset=f8(mode)
 return"".join(chr(offset+byte)for byte in data)
def eb(data,mode):
 mapped=f7(data,mode)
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
def cA(data,mode,line_size,eol):
 raw=eb(data,mode);mapped=f7(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);pX=len(mapped)-basic
 rv=raw.count(b"-");gT=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,pX,rv,gT,nx,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def f6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cA(data,alphabet_mode,line_size,eol)
def bY(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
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
 offset=f8(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nD(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=f6(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"punycode_body_chars":8*(kf-
  iU),"delimiter_hyphens":8*iU,"line_crlfs":8*len(eol)*
  nx,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pV
  else 8*len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bY(gR,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"puny",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "delimiter_hyphens",iU),("text_bytes",len(text)),(
  "basic_count",m8),("nonbasic_count",mK),(
  "first_hyphen_pos",ix),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"puny_text":text,"hyphen_chars":iU,"puny_data":
  payload,"puny_encoded":rj}
def gj(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gi(data,mode):
 offset=gj(mode)
 return"".join(chr(offset+byte)for byte in data)
qS=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gf(ch,mode):
 if mode=="optional":
  return ch in qS
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gh(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in qS:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in qS and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def eh(data,mode):
 mapped=gi(data,mode)
 if mode=="optional":
  return gh(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def jS(raw,mode):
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
def cH(data,mode,line_size,eol):
 raw=eh(data,mode);mapped=gi(data,mode)
 direct=sum(1 for ch in mapped if gf(ch,mode));si=len(mapped)-direct
 starts,terms=jS(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,si,len(starts),starts[0]if starts else-1,nx,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gg(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cH(data,alphabet_mode,line_size,eol)
def b4(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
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
 offset=gj(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n4(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=gg(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"utf7_body_chars":8*(kf-iU-
  lH),"shift_starts":8*iU,"shift_terminators":8*
  lH,"line_crlfs":8*len(eol)*nx,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pV else 8*len(iH),
  "footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=b4(gR,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"utf7",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "shift_starts",iU),("text_bytes",len(text)),("direct_count",
  m8),("shifted_count",mK),("first_shift_pos",ix),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",lH),("shift_start_positions",nS),(
  "shift_terminator_positions",qD))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"utf7_text":text,"shift_chars":iU,"utf7_data":
  payload,"utf7_encoded":rj}
def ge(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gd(byte,mode):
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
def eg(data,mode):
 return"".join(gd(byte,mode)for byte in data).encode("ascii")
def jR(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;mU=0;i=0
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
    mU+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 ma=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-ma-u_count-mU
 return(ma,u_count,esc,first,mU,tuple(dist),other)
def cG(data,mode,line_size,eol):
 raw=eg(data,mode)
 (ma,u_count,esc,first,mU,dist,other)=jR(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ma,u_count,esc,first,nx,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mU,
  dist,other)
 return body,encoded_chars,stats,lines
def gc(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cG(data,alphabet_mode,line_size,eol)
def b3(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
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
 back=bytes(out);again,_c,_s,_l=cG(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n2(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=gc(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"backslash_chars":8*m8,"u_chars":8*
  mK,"hex_digit_chars":8*lH,"other_body_chars":8*qD,
  "line_crlfs":8*len(eol)*nx,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=b3(gR,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"uesc",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("backslash_count"
  ,m8),("u_count",mK),("first_escape_pos",ix),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lH),("hex_digit_distribution",nS),(
  "other_body_chars",qD))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"uesc_text":text,"escape_chars":iU,"uesc_data":
  payload,"uesc_encoded":rj}
def fZ(byte,mode):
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
def d8(data,mode):
 return"".join(fZ(byte,mode)for byte in data).encode("ascii")
def eT(mode):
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
def jG(raw,mode):
 dist=[0]*16;ent=0;first= -1;mU=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=eT(mode);i=0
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
     mU+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-mU-semi
 return(amp,hash_count,ent,first,mU,tuple(dist),other,x_count,semi
  )
def cx(data,mode,line_size,eol):
 raw=d8(data,mode)
 (amp,hash_count,ent,first,mU,dist,other,x_count,semi)=jG(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,nx,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mU,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def fY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cx(data,alphabet_mode,line_size,eol)
def bV(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eT(mode)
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
 back=bytes(out);again,_c,_s,_l=cx(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mT(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=fY(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,x_count,
  lA)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"ampersand_chars":8*m8,"hash_chars":8*
  mK,"x_chars":8*x_count,"hex_digit_chars":8*lH,
  "semicolon_chars":8*lA,"other_body_chars":8*qD,
  "line_crlfs":8*len(eol)*nx,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bV(gR,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"hent",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "entity_count",iU),("text_bytes",len(text)),("ampersand_count"
  ,m8),("hash_count",mK),("first_entity_pos",ix),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lH),("hex_digit_distribution",nS),(
  "other_body_chars",qD),("x_count",x_count),("semicolon_count",
  lA),("body_chars",kf))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"hent_text":text,"entity_chars":iU,"hent_data":
  payload,"hent_encoded":rj}
def hK(byte,mode):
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
def eO(data,mode):
 return"".join(hK(byte,mode)for byte in data).encode("ascii")
def fX(mode):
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
def lY(raw,mode):
 dist=[0]*16;ent=0;first= -1;mU=0;ma=0;rA=0;space=0
 pat=fX(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ma+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));rA+=lead
   for c in digits:
    mU+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ma-mU-space
 return(ma,rA,ent,first,mU,tuple(dist),other,space,
  mU-rA)
def cX(data,mode,line_size,eol):
 raw=eO(data,mode)
 (ma,rA,ent,first,mU,dist,other,space,qj)=lY(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ma,rA,ent,first,nx,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mU,
  dist,other,space,qj)
 return body,encoded_chars,stats,lines
def hJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cX(data,alphabet_mode,line_size,eol)
def cu(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fX(mode)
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
 back=bytes(out);again,_c,_s,_l=cX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o1(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=hJ(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,x_count,
  lA)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"backslash_chars":8*m8,
  "leading_zero_hex_digit_chars":8*mK,"other_hex_digit_chars":8*
  lA,"space_chars":8*x_count,"other_body_chars":8*qD,
  "line_crlfs":8*len(eol)*nx,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=cu(gR,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"css",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("backslash_count"
  ,m8),("leading_zero_hex_digit_count",mK),(
  "first_escape_pos",ix),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lH),(
  "hex_digit_distribution",nS),("other_body_chars",qD),(
  "space_count",x_count),("other_hex_digit_count",lA),(
  "body_chars",kf))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"css_text":text,"escape_chars":iU,"css_data":
  payload,"css_encoded":rj}
def jK(byte,mode):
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
def f2(data,mode):
 return"".join(jK(byte,mode)for byte in data).encode("ascii")
def hN(mode):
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
def oE(raw,mode):
 dist=[0]*16;ent=0;first= -1;mU=0;ma=0;u_count=0;brace=0;mM=0
 pat=hN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ma+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mM+=1
   for c in digits:
    mU+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ma-u_count-brace-mU
 return(ma,u_count,ent,first,mU,tuple(dist),other,brace,
  mM)
def d9(data,mode,line_size,eol):
 raw=f2(data,mode)
 (ma,u_count,ent,first,mU,dist,other,brace,mM)=oE(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ma,u_count,ent,first,nx,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mU,
  dist,other,brace,mM)
 return body,encoded_chars,stats,lines
def jJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d9(data,alphabet_mode,line_size,eol)
def c7(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hN(mode)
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
 back=bytes(out);again,_c,_s,_l=d9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ry(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=jJ(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,x_count,
  lA)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"backslash_chars":8*m8,"u_chars":8*
  mK,"brace_chars":8*x_count,"hex_digit_chars":8*lH,
  "other_body_chars":8*qD,"line_crlfs":8*len(eol)*nx,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pV else 8*
  len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=c7(gR,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"js",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("backslash_count"
  ,m8),("u_count",mK),("first_escape_pos",ix),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lH),("hex_digit_distribution",nS),(
  "other_body_chars",qD),("brace_count",x_count),(
  "first_hex_digit_one_count",lA),("body_chars",kf))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"js_text":text,"escape_chars":iU,"js_data":payload
  ,"js_encoded":rj}
def e0(byte,mode):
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
def dg(data,mode):
 return"".join(e0(byte,mode)for byte in data).encode("ascii")
def ee(mode):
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
def hR(raw,mode):
 dist=[0]*16;ent=0;first= -1;mU=0;ma=0;x_count=0;brace=0;mM=0
 pat=ee(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ma+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mM+=1
   for c in digits:
    mU+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ma-x_count-brace-mU
 return(ma,x_count,ent,first,mU,tuple(dist),other,brace,
  mM)
def b0(data,mode,line_size,eol):
 raw=dg(data,mode)
 (ma,x_count,ent,first,mU,dist,other,brace,mM)=hR(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ma,x_count,ent,first,nx,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mU,
  dist,other,brace,mM)
 return body,encoded_chars,stats,lines
def eZ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b0(data,alphabet_mode,line_size,eol)
def bM(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ee(mode)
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
 back=bytes(out);again,_c,_s,_l=b0(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lx(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=eZ(payload,alphabet_mode,
  line_size,eol)
 (m8,mK,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,x_count,
  lA)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"backslash_chars":8*m8,"x_chars":8*
  mK,"brace_chars":8*x_count,"hex_digit_chars":8*lH,
  "other_body_chars":8*qD,"line_crlfs":8*len(eol)*nx,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pV else 8*
  len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bM(gR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"regex",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("backslash_count"
  ,m8),("x_count",mK),("first_escape_pos",ix),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lH),("hex_digit_distribution",nS),(
  "other_body_chars",qD),("brace_count",x_count),(
  "first_hex_digit_one_count",lA),("body_chars",kf))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"regex_text":text,"escape_chars":iU,"regex_data":
  payload,"regex_encoded":rj}
dO={}
def qQ(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def fQ(packed_bytes,n,coder="lzma2",ns="identifiers",bcj
 =False,iz=False,files=1,folders=None,fk=None,
 gU=None):
 if folders is None:
  folders=1;fk=[packed_bytes];gU=[n]
 pack=(1+qQ(0)+qQ(folders)+1+sum(qQ(x)for x in
  fk)+1+1+4*folders+1)
 if coder=="lzma1":
  gF=1+3+qQ(5)+5
 elif coder=="copy":
  gF=1+1
 else:
  gF=1+1+qQ(1)+1
 if bcj:
  gF+=1+4
 unpack=(1+1+qQ(folders)+1+folders*(qQ(2 if bcj else 1)+
  gF)+1+sum(qQ(x)for x in gU)+(qQ(n)if bcj
  else 0)+1+1+4*folders+1)
 if ns=="none":
  name_prop=0;name_bytes=0
 elif ns=="x":
  name_bytes=4;name_prop=1+qQ(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+qQ(1+24*files)+1+24*files
 kz=(1+qQ(files)+name_prop+(32 if iz else 0)+1)
 total=1+1+pack+unpack+1+kz+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":kz,
  "name_bytes":name_bytes,"name_prop":name_prop}
def je(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jl=False,qg=4,coder="lzma2",
 container_mode="primary",ns="identifiers",solid=None,bcj=False,
 iz=False):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 wlit=max(1,mg(v))if v else 0
 mD=chunk_size if coder=="lzma2"else max(1,n)
 j7=[seq[i:i+mD]for i in range(0,n,mD)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;cR=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;dy=0;he=0
 packed_bits=0;ke=0;decoded=[];ok=True;fk=[]
 for ci,chunk in enumerate(j7):
  base=ci*mD;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;iM=0;counts["uncompressed_chunk"]+=1
   ke+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ke))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;he+=pad;packed_bits+=payload+pad
   fk.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,iM,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=jM(chunk,i,window,max_len,overlap,jl)
   gP=ell<min_match
   if lazy and not gP and i+1<m:
    pb,_dn=jM(chunk,i+1,window,max_len,overlap,jl)
    if pb>=ell+1:
     gP=True
   if gP:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qg>0 else[];tokens=[];lI=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pz=mg(ell)
    if qg>0 and arg in ring:
     slot=ring.index(arg);charge=4+pz;tkind="rep_match"
    else:
     slot= -1;charge=20+pz;tkind="explicit_match"
    if qg>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qg:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lI+=charge
  if coder=="lzma1":
   choice="lzma";iM=0;payload=lI+32;pad=(-payload)%8;sf=0
   reset="lzma1"
  else:
   g5=lI+32;pL=(-g5)%8;eI=m*wlit
   lL=(-eI)%8
   if 48+g5+pL<=24+eI+lL:
    choice="lzma"
   else:
    choice="uncompressed"
   sf=(24+eI+lL-(48+g5+pL))
   if choice=="lzma":
    iM=48;payload=g5;pad=pL;reset="dict+state+props"
   else:
    iM=24;payload=eI;pad=lL;reset="uncompressed"
    sf= -sf
  chunk_headers+=iM;he+=pad;packed_bits+=iM+payload+pad
  fk.append((iM+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iM,payload,pad,sf))
  if choice=="lzma":
   cR+=lI;dy+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    ke+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ke))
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
   uncomp_bits+=payload;ke+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ke))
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
 if solid=="nonsolid"and len(j7)>1:
  end_control=8*len(j7)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=fQ(packed_bytes,n,coder=coder,ns=ns,bcj=
   bcj,iz=iz,files=files,folders=len(j7)or 1,
   fk=fk or[0],gU=[len(c)for c in
   j7]or[0])
 else:
  meta=fQ(packed_bytes,n,coder=coder,ns=ns,bcj=
   bcj,iz=iz,files=files)
 signature=256;fv=8*meta["bytes"]
 if container_mode=="encoded_header":
  rr=meta["bytes"];fo=24+8*rr+8
  enc=fQ(fo//8,rr);mG=1+enc["pack"]+enc["unpack"]+1
  fv=8*mG+fo
  meta=dict(meta,bytes=mG,encoded_header_packed=fo)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fv=0
 elif container_mode=="no_container":
  signature=0;fv=0
 fJ=cR+uncomp_bits
 split={"signature":signature,"metadata":fv,"chunk_headers":
  chunk_headers,"tokens":fJ,"end_marker":dy,
  "padding":he,"end_control":end_control}
 total=sum(split.values());payload=fJ+dy;header=total-payload
 fixed=total-fJ
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(j7),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dO={}
def e2(byte,mode):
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
def dh(data,mode):
 return"".join(e2(byte,mode)for byte in data).encode("ascii")
def ef(mode):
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
def hS(raw,mode):
 dist=[0]*16;ent=0;first= -1;mU=0;dollar=0;quote=0;ma=0;u_count=0
 zero=0;one=0;pat=ef(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ma+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    mU+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ma-u_count-zero-one-mU
 return(dollar,quote,ma,u_count,zero,one,ent,first,mU,tuple
  (dist),other)
def b1(data,mode,line_size,eol):
 raw=dh(data,mode)
 (dollar,quote,ma,u_count,zero,one,ent,first,mU,dist,other)\
  =hS(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ma,u_count,zero,one,ent,first,nx,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,mU,dist,other)
 return body,encoded_chars,stats,lines
def e1(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b1(data,alphabet_mode,line_size,eol)
def bN(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ef(mode)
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
 back=bytes(out);again,_c,_s,_l=b1(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lC(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=e1(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,m8,u_count,zero_count,one_count,
  iU,ix,nx,jE,max_line_len,mean_line_len
  ,lH,nS,qD)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*m8,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  lH,"other_body_chars":8*qD,"line_crlfs":8*len(eol)*
  nx,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pV
  else 8*len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bN(gR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"shell",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",m8)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",ix),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lH),(
  "hex_digit_distribution",nS),("other_body_chars",qD),(
  "body_chars",kf))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"shell_text":text,"escape_chars":iU,"shell_data":
  payload,"shell_encoded":rj}
fT=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def eX(byte,mode):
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
def c8(data,mode):
 return"".join(eX(byte,mode)for byte in data).encode("ascii")
def ea(mode):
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
def hO(raw,mode):
 lq=mode in fT;dist=[0]*(8 if lq else 16);ent=0;first= -1
 dollar=0;quote=0;ma=0;u_count=0;x_count=0;iZ=0;mU=0
 pat=ea(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ma+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lq:
    iZ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mU+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ma-u_count-x_count-iZ-mU
 return(dollar,quote,ma,u_count,x_count,iZ,ent,first,
  mU,tuple(dist),other)
def bW(data,mode,line_size,eol):
 raw=c8(data,mode)
 (dollar,quote,ma,u_count,x_count,iZ,ent,first,mU,
  dist,other)=hO(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eX(byte,mode).encode("ascii")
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
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ma,u_count,x_count,iZ,ent,first,
  nx,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,mU,dist,other)
 return body,encoded_chars,stats,lines
def eW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bW(data,alphabet_mode,line_size,eol)
def bH(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ea(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in fT:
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
 back=bytes(out);again,_c,_s,_l=bW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lm(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=eW(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,m8,u_count,x_count,octal_digit_count,
  iU,ix,nx,jE,max_line_len,mean_line_len
  ,lH,nS,qD)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*m8,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lH,"other_body_chars":8*qD,"line_crlfs":8*len(eol)*
  nx,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pV
  else 8*len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bH(gR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"octal",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",m8)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ix),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lH),("digit_distribution",nS),("other_body_chars",
  qD),("body_chars",kf))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"octal_text":text,"escape_chars":iU,"octal_data":
  payload,"octal_encoded":rj}
co=("octalesc",)
def hM(byte,mode):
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
def eU(data,mode):
 return"".join(hM(byte,mode)for byte in data).encode("ascii")
def f0(mode):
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
def l0(raw,mode):
 lq=mode in co;dist=[0]*(8 if lq else 16);ent=0
 first= -1;dollar=0;quote=0;ma=0;u_count=0;x_count=0;iZ=0;mU=0
 pat=f0(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ma+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lq:
    iZ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mU+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ma-u_count-x_count-iZ-mU
 return(dollar,quote,ma,u_count,x_count,iZ,ent,first,
  mU,tuple(dist),other)
def c5(data,mode,line_size,eol):
 raw=eU(data,mode)
 (dollar,quote,ma,u_count,x_count,iZ,ent,first,mU,
  dist,other)=l0(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=hM(byte,mode).encode("ascii")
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
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ma,u_count,x_count,iZ,ent,first,
  nx,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,mU,dist,other)
 return body,encoded_chars,stats,lines
def hL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c5(data,alphabet_mode,line_size,eol)
def cy(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f0(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in co:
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
 back=bytes(out);again,_c,_s,_l=c5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pp(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=hL(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,m8,u_count,x_count,octal_digit_count,
  iU,ix,nx,jE,max_line_len,mean_line_len
  ,lH,nS,qD)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*m8,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lH,"other_body_chars":8*qD,"line_crlfs":8*len(eol)*
  nx,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pV
  else 8*len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=cy(gR,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"hex",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",m8)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ix),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lH),("digit_distribution",nS),("other_body_chars",
  qD),("body_chars",kf))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"hex_text":text,"escape_chars":iU,"hex_data":
  payload,"hex_encoded":rj}
eL=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bl=("octalesc",)
def d6(byte,mode):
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
def ct(data,mode):
 return"".join(d6(byte,mode)for byte in data).encode("ascii")
def cV(mode):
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
def d4(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def fV(raw,mode):
 ie=mode in eL;lq=mode in bl
 if ie:
  dist=[0]*2
 elif lq:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;ma=0;zero_count=0;x_count=0
 iZ=0;mU=0;gy=0;pat=cV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=d4(m,mode);b_count+=token.count(98)
   ma+=token.count(92);x_count+=token.count(120)
   if ie:
    gy+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lq:
    iZ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mU+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-ma-zero_count-x_count-iZ\
  -mU
 return(b_count,one_count,ma,zero_count,x_count,iZ,ent,
  first,mU,tuple(dist),other,gy)
def bE(data,mode,line_size,eol):
 raw=ct(data,mode)
 (b_count,one_count,ma,zero_count,x_count,iZ,ent,first,
  mU,dist,other,gy)=fV(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=d6(byte,mode).encode("ascii")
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
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,ma,zero_count,x_count,iZ,ent,
  first,nx,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,mU,dist,other,gy)
 return body,encoded_chars,stats,lines
def d5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bE(data,alphabet_mode,line_size,eol)
def bm(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cV(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=d4(m,mode)
   if mode in eL:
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
 back=bytes(out);again,_c,_s,_l=bE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ic(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=d5(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,m8,zero_count,x_count,octal_digit_count,
  iU,ix,nx,jE,max_line_len,mean_line_len
  ,lH,nS,qD,binary_digit_count)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*m8,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*lH,"other_body_chars":8*qD,
  "line_crlfs":8*len(eol)*nx,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pV else 8*len(iH),"footer_crlf":0 if
  pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bm(gR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"binary",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",m8),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",ix),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lH),(
  "digit_distribution",nS),("other_body_chars",qD),(
  "body_chars",kf),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"binary_text":text,"escape_chars":iU,"binary_data"
  :payload,"binary_encoded":rj}
dK=("primary","boundary","check","minimal","chrprint")
a6=("primary","boundary","check","minimal","chrprint",
 "dent")
a1=("binesc",);a7=("octalesc",)
def c4(byte,mode):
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
def bT(data,mode):
 return"".join(c4(byte,mode)for byte in data).encode("ascii"
  )
def cv(mode):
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
def cY(m,mode):
 return m.group(1)
def eP(raw,mode):
 gL=mode in a6;ie=mode in a1
 lq=mode in a7
 if gL:
  dist=[0]*10
 elif ie:
  dist=[0]*2
 elif lq:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;ma=0;binary_digit_count=0
 x_count=0;iZ=0;mU=0;pat=cv(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cY(m,mode);d_count+=token.count(100)
   ma+=token.count(92);x_count+=token.count(120)
   if gL:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ie:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif lq:
    iZ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mU+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-ma-binary_digit_count-x_count\
  -iZ-mU
 total_digit_count=decimal_digit_count+binary_digit_count+iZ+mU
 return(d_count,decimal_digit_count,ma,binary_digit_count,x_count,
  iZ,ent,first,mU,tuple(dist),other,total_digit_count)
def bn(data,mode,line_size,eol):
 raw=bT(data,mode)
 (d_count,decimal_digit_count,ma,binary_digit_count,x_count,
  iZ,ent,first,mU,dist,other,total_digit_count)=eP(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=c4(byte,mode).encode("ascii")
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
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,ma,binary_digit_count,x_count,
  iZ,ent,first,nx,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,mU,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def cZ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bn(data,alphabet_mode,line_size,eol)
def bc(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cv(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cY(m,mode)
   if mode in dK:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a1:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a7:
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
def gK(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=cZ(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,m8,binary_digit_count,x_count,
  octal_digit_count,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,
  total_digit_count)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*m8,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lH,"other_body_chars":8*
  qD,"line_crlfs":8*len(eol)*nx,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pV else 8*len(iH),
  "footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bc(gR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"decimal",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  m8),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ix),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lH),("digit_distribution",
  nS),("other_body_chars",qD),("body_chars",kf),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"decimal_text":text,"escape_chars":iU,
  "decimal_data":payload,"decimal_encoded":rj}
dR=("primary","boundary","check","minimal","chrprint")
ba=("primary","boundary","check","minimal","chrprint")
aQ=("descesc","dent");a3=("binesc",)
bb=("octalesc",)
def di(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cE(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dk(byte,mode):
 if mode=="minimal":
  return"\\t"+cE(byte)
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
  return"\\t"+di(byte)
 return"\\t"+di(byte)
def b2(data,mode):
 return"".join(dk(byte,mode)for byte in data).encode("ascii"
  )
def cF(mode):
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
def e4(raw,mode):
 hx=mode in ba
 gL=mode in aQ
 ie=mode in a3;lq=mode in bb
 if hx:
  dist=[0]*3
 elif gL:
  dist=[0]*10
 elif ie:
  dist=[0]*2
 elif lq:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;ma=0;decimal_digit_count=0
 x_count=0;iZ=0;mU=0;pat=cF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bO(m,mode)
   t_count+=token.count(116);ma+=token.count(92);x_count+=token.count(120)
   if hx:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gL:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ie:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lq:
    iZ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mU+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-ma-decimal_digit_count\
  -x_count-iZ-mU
 total_digit_count=ternary_digit_count+decimal_digit_count+iZ+mU
 return(t_count,ternary_digit_count,ma,decimal_digit_count,x_count
  ,iZ,ent,first,mU,tuple(dist),other,total_digit_count)
def bv(data,mode,line_size,eol):
 raw=b2(data,mode)
 (t_count,ternary_digit_count,ma,decimal_digit_count,x_count,
  iZ,ent,first,mU,dist,other,total_digit_count)=e4(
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
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,ma,decimal_digit_count,x_count
  ,iZ,ent,first,nx,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,mU,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dj(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bv(data,alphabet_mode,line_size,eol)
def bj(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cF(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bO(m,mode)
   if mode in dR:
    value=int(digits,3)
   elif mode=="descesc":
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
 back=bytes(out);again,_c,_s,_l=bv(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hw(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=dj(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,m8,decimal_digit_count,x_count,
  octal_digit_count,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,
  total_digit_count)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*m8,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lH,"other_body_chars":8*
  qD,"line_crlfs":8*len(eol)*nx,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pV else 8*len(iH),
  "footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bj(gR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"ternary",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  m8),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ix),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lH),("digit_distribution",
  nS),("other_body_chars",qD),("body_chars",kf),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"ternary_text":text,"escape_chars":iU,
  "ternary_data":payload,"ternary_encoded":rj}
bS=("primary","boundary","check","minimal","chrprint")
aJ=("primary","boundary","check","minimal",
 "chrprint")
aD=("ternesc",);aC=("descesc","dent")
aH=("binesc",);aK=("octalesc",)
def bI(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bs(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def ax(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bK(byte,mode):
 if mode=="minimal":
  return"\\q"+bs(byte)
 if mode=="ternesc":
  return"\\t"+ax(byte)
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
def bt(mode):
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
def a5(m,mode):
 return m.group(1)
def cB(raw,mode):
 dE=mode in aJ
 hx=mode in aD
 gL=mode in aC
 ie=mode in aH
 lq=mode in aK
 if dE:
  dist=[0]*4
 elif hx:
  dist=[0]*3
 elif gL:
  dist=[0]*10
 elif ie:
  dist=[0]*2
 elif lq:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;ma=0;ternary_digit_count=0
 x_count=0;iZ=0;mU=0;pat=bt(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a5(m,mode)
   q_count+=token.count(113);ma+=token.count(92);x_count+=token.count(120)
   if dE:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hx:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gL:
    for c in digits:
     dist[c-48]+=1
   elif ie:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lq:
    iZ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mU+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-ma-ternary_digit_count\
  -x_count-iZ-mU
 total_digit_count=quaternary_digit_count+ternary_digit_count+iZ\
  +mU
 return(q_count,quaternary_digit_count,ma,ternary_digit_count,
  x_count,iZ,ent,first,mU,tuple(dist),other,
  total_digit_count)
def a0(data,mode,line_size,eol):
 raw=bg(data,mode)
 (q_count,quaternary_digit_count,ma,ternary_digit_count,x_count,
  iZ,ent,first,mU,dist,other,total_digit_count)=cB(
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
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,ma,ternary_digit_count,
  x_count,iZ,ent,first,nx,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mU,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a0(data,alphabet_mode,line_size,eol)
def aM(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bt(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a5(m,mode)
   if mode in bS:
    value=int(digits,4)
   elif mode in aD:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aH:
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
 back=bytes(out);again,_c,_s,_l=a0(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dD(seq,line_size=64,alphabet_mode="primary",hf
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=bJ(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,m8,ternary_digit_count,x_count,
  octal_digit_count,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,
  total_digit_count)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*m8,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lH,
  "other_body_chars":8*qD,"line_crlfs":8*len(eol)*nx,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pV else 8*
  len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=aM(gR,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"quaternary",data_mode,n,8*len(iN),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  m8),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ix),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lH),("digit_distribution",
  nS),("other_body_chars",qD),("body_chars",kf),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"quaternary_text":text,"escape_chars":iU,
  "quaternary_data":payload,"quaternary_encoded":rj}
dP=("primary","boundary","check","minimal","chrprint")
a8=("primary","boundary","check","minimal","chrprint")
aE=("quatesc",);aP=("ternesc",)
aO=("descesc","dent");a2=("binesc",)
a9=("octalesc",)
def db(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cC(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ay(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aN(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dd(byte,mode):
 if mode=="minimal":
  return"\\5"+cC(byte)
 if mode=="quatesc":
  return"\\q"+ay(byte)
 if mode=="ternesc":
  return"\\t"+aN(byte)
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
  return"\\5"+db(byte)
 return"\\5"+db(byte)
def bZ(data,mode):
 return"".join(dd(byte,mode)for byte in data).encode("ascii"
  )
def cD(mode):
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
def eY(raw,mode):
 hl=mode in a8
 dE=mode in aE
 hx=mode in aP
 gL=mode in aO
 ie=mode in a2;lq=mode in a9
 if hl:
  dist=[0]*5
 elif dE:
  dist=[0]*4
 elif hx:
  dist=[0]*3
 elif gL:
  dist=[0]*10
 elif ie:
  dist=[0]*2
 elif lq:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;ma=0
 quaternary_digit_count=0;x_count=0;iZ=0;mU=0
 pat=cD(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bL(m,mode)
   if hl:
    five_count+=token.count(53)
   ma+=token.count(92);x_count+=token.count(120)
   if hl:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif dE:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hx:
    for c in digits:
     dist[c-48]+=1
   elif gL:
    for c in digits:
     dist[c-48]+=1
   elif ie:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lq:
    iZ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mU+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-ma-quaternary_digit_count\
  -x_count-iZ-mU
 total_digit_count=senary_digit_count+quaternary_digit_count+iZ+mU
 return(five_count,senary_digit_count,ma,quaternary_digit_count,
  x_count,iZ,ent,first,mU,tuple(dist),other,
  total_digit_count)
def bu(data,mode,line_size,eol):
 raw=bZ(data,mode)
 (five_count,senary_digit_count,ma,quaternary_digit_count,x_count,
  iZ,ent,first,mU,dist,other,total_digit_count)=eY(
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
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,ma,quaternary_digit_count,
  x_count,iZ,ent,first,nx,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mU,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dc(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bu(data,alphabet_mode,line_size,eol)
def bh(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cD(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bL(m,mode)
   if mode in dP:
    value=int(digits,5)
   elif mode in aE:
    value=int(digits,4)
   elif mode in aP:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a2:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a9:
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
def hk(seq,line_size=64,alphabet_mode="primary",hf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=dc(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,m8,quaternary_digit_count,x_count,
  octal_digit_count,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,
  total_digit_count)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*m8,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lH,
  "other_body_chars":8*qD,"line_crlfs":8*len(eol)*nx,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pV else 8*
  len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=bh(gR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"quinary",data_mode,n,8*len(iN),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",m8),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ix),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lH),("digit_distribution",nS),("other_body_chars",
  qD),("body_chars",kf),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"quinary_text":text,"escape_chars":iU,
  "quinary_data":payload,"quinary_encoded":rj}
bC=("primary","boundary","check","minimal","chrprint")
aF=("primary","boundary","check","minimal",
 "chrprint")
ab=("tetraesc",);ak=("triesc",)
ai=("duoesc",);ao=("unesc",)
aA=("nonesc",);an=("octesc",)
aj=("septesc",);aB=("senesc",)
at=("quinesc",);ad=("quatesc",)
au=("ternesc",);ar=("descesc","dent")
az=("binesc",);aG=("octalesc",)
def bo(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def be(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def ah(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def am(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def al(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aw(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def ap(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aq(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bq(byte,mode):
 if mode=="minimal":
  return"\\p"+be(byte)
 if mode=="tetraesc":
  return"\\q"+aa(byte)
 if mode=="triesc":
  return"\\t"+ah(byte)
 if mode=="duoesc":
  return"\\d"+ae(byte)
 if mode=="unesc":
  return"\\u"+am(byte)
 if mode=="nonesc":
  return"\\9"+av(byte)
 if mode=="octesc":
  return"\\8"+al(byte)
 if mode=="septesc":
  return"\\7"+ag(byte)
 if mode=="senesc":
  return"\\6"+aw(byte)
 if mode=="quinesc":
  return"\\5"+ap(byte)
 if mode=="quatesc":
  return"\\q"+ac(byte)
 if mode=="ternesc":
  return"\\t"+aq(byte)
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
  return"\\p"+bo(byte)
 return"\\p"+bo(byte)
def a4(data,mode):
 return"".join(bq(byte,mode)for byte in data).encode(
  "ascii")
def bf(mode):
 if mode=="minimal":
  return re.compile(rb"\\p(0|[1-9ABCDE][0-9ABCDE]{0,2})")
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
 return re.compile(rb"\\p([0-9ABCDE]{3})")
def aZ(m,mode):
 return m.group(1)
def bX(raw,mode):
 cN=mode in aF
 cQ=mode in ab
 eF=mode in ak
 er=mode in ai
 fM=mode in ao
 iY=mode in aA
 fx=mode in an
 eC=mode in aj
 jb=mode in aB
 hl=mode in at
 dE=mode in ad
 hx=mode in au
 gL=mode in ar
 ie=mode in az
 lq=mode in aG
 if cN:
  dist=[0]*15
 elif cQ:
  dist=[0]*14
 elif eF:
  dist=[0]*13
 elif er:
  dist=[0]*12
 elif fM:
  dist=[0]*11
 elif iY:
  dist=[0]*9
 elif fx:
  dist=[0]*8
 elif eC:
  dist=[0]*7
 elif jb:
  dist=[0]*6
 elif hl:
  dist=[0]*5
 elif dE:
  dist=[0]*4
 elif hx:
  dist=[0]*3
 elif gL:
  dist=[0]*10
 elif ie:
  dist=[0]*2
 elif lq:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;p_count=0;pentadecary_digit_count=0;ma=0
 tetradecary_digit_count=0;x_count=0;iZ=0;mU=0
 pat=bf(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=aZ(m,mode)
   if cN:
    p_count+=token.count(112)
   ma+=token.count(92);x_count+=token.count(120)
   if cN:
    pentadecary_digit_count+=len(digits)
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif cQ:
    tetradecary_digit_count+=len(digits)
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif eF:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif er:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif fM:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif iY:
    for c in digits:
     dist[c-48]+=1
   elif fx:
    for c in digits:
     dist[c-48]+=1
   elif eC:
    for c in digits:
     dist[c-48]+=1
   elif jb:
    for c in digits:
     dist[c-48]+=1
   elif hl:
    for c in digits:
     dist[c-48]+=1
   elif dE:
    for c in digits:
     dist[c-48]+=1
   elif hx:
    for c in digits:
     dist[c-48]+=1
   elif gL:
    for c in digits:
     dist[c-48]+=1
   elif ie:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lq:
    iZ+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mU+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-p_count-pentadecary_digit_count-ma-tetradecary_digit_count\
  -x_count-iZ-mU
 total_digit_count=pentadecary_digit_count+tetradecary_digit_count+iZ\
  +mU
 return(p_count,pentadecary_digit_count,ma,tetradecary_digit_count
  ,x_count,iZ,ent,first,mU,tuple(dist),other,
  total_digit_count)
def aL(data,mode,line_size,eol):
 raw=a4(data,mode)
 (p_count,pentadecary_digit_count,ma,tetradecary_digit_count,
  x_count,iZ,ent,first,mU,dist,other,total_digit_count)=bX(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bq(byte,mode).encode("ascii")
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
 nx=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(p_count,pentadecary_digit_count,ma,tetradecary_digit_count
  ,x_count,iZ,ent,first,nx,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mU,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bp(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aL(data,alphabet_mode,line_size,eol)
def aI(body,mode,line_size,eol,m6):
 if not body:
  return b""if not m6 else None
 oX=[];pos=0
 for idx,ln in enumerate(m6):
  q5=body[pos:pos+ln]
  if len(q5)!=ln:
   return None
  pos+=ln;oX.append(q5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oX:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oX)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bf(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=aZ(m,mode)
   if mode in bC:
    value=int(digits,15)
   elif mode in ab:
    value=int(digits,14)
   elif mode in ak:
    value=int(digits,13)
   elif mode in ai:
    value=int(digits,12)
   elif mode in ao:
    value=int(digits,11)
   elif mode in aA:
    value=int(digits,9)
   elif mode in an:
    value=int(digits,8)
   elif mode in aj:
    value=int(digits,7)
   elif mode in aB:
    value=int(digits,6)
   elif mode in at:
    value=int(digits,5)
   elif mode in ad:
    value=int(digits,4)
   elif mode in au:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in az:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aG:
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
 back=bytes(out);again,_c,_s,_l=aL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def cM(seq,line_size=64,alphabet_mode="primary",
 hf="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ga(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mg(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nV=(data_bits+7)//8;data_bytes=dict_bytes+nV
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nV*8-data_bits)).to_bytes(nV,"big")if nV else b""
  else:
   sym=bytes(nV)
  payload=dictionary+sym;byte_pad=nV*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iO=(f"-----begin {member_name}-----")
  iH=(f"-----end {member_name}-----")
 else:
  iO=(f"-----BEGIN {member_name}-----")
  iH=(f"-----END {member_name}-----")
 iN=iO.encode()+eol;iG=iH.encode()+eol
 rj,kf,stats,lines=bp(payload,alphabet_mode
  ,line_size,eol)
 (p_count,pentadecary_digit_count,m8,tetradecary_digit_count,
  x_count,octal_digit_count,iU,ix,nx,jE,
  max_line_len,mean_line_len,lH,nS,qD,
  total_digit_count)=stats
 nu=len(lines)
 pV=container_mode in("no_header_footer","header_footer_excluded")
 kE=b""if pV else iN
 kF=b""if pV else iG;body=rj+(eol if lines else b"")
 text=kE+body+kF
 split={"header":0 if pV else 8*len(iO),"header_crlf":0 if
  pV else 8*len(eol),"p_chars":8*p_count,"pentadecary_digit_chars":
  8*pentadecary_digit_count,"backslash_chars":8*m8,
  "tetradecary_digit_chars":8*tetradecary_digit_count,"x_chars":8*x_count
  ,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lH
  ,"other_body_chars":8*qD,"line_crlfs":8*len(eol)*nx,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pV else 8*
  len(iH),"footer_crlf":0 if pV else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hh=data_bits;iM=total-hh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pV:
   if not raw.startswith(iN):
    ok=False
   raw=raw[len(iN):]
   if not raw.endswith(iG):
    ok=False
   raw=raw[:len(raw)-len(iG)]if iG else raw
  gR=raw
  if gR!=body:
   ok=False
  hg=aI(gR,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hg is None:
   ok=False;hg=b""
  kp=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hg)!=kp:
   ok=False
  if alphabet_mode=="check":
   if len(hg)<4:
    ok=False;hg=b""
   else:
    body,chk=(hg[:-4],hg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hg=body
  if hg!=payload:
   ok=False
  if len(hg)!=data_bytes:
   ok=False
  fork=hg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eE=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eE-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ke=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ke+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ke))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iM/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iM\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nA=((0,n,"pentadecary",data_mode,n,8*len(iN),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(iO,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nu,len(iN),kf,nx,byte_pad,len
  (text),kf,nu,iU,len(iG),len(
  iG),len(text),line_size,data_mode,len(iN),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iO.encode()),tuple(iH.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iN)),("data_bytes",data_bytes),("lines",
  nu),("encoded_chars",kf),("line_breaks",nx),(
  "escape_count",iU),("text_bytes",len(text)),("p_count",p_count
  ),("pentadecary_digit_count",pentadecary_digit_count),(
  "backslash_count",m8),("tetradecary_digit_count",
  tetradecary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ix),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lH),("digit_distribution",nS),("other_body_chars",
  qD),("body_chars",kf),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":iM,"preamble":iM,
  "payload":hh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nA,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iM,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nx,"archive_pad_bytes":nx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,kf,nx,kf),
  "trailer_hex":(tuple(iG),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iN),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iN),"main_block":len
  (iN),"file_block":len(iN),"archive_block_bytes":len(
  iN)+len(iG),"dir_offset":len(iN),
  "dir_length":nu,"offsets":(len(iN),),"header_bytes":
  iN,"pentadecary_text":text,"escape_chars":iU,
  "pentadecary_data":payload,"pentadecary_encoded":rj}
def bB(ids):
 key=tuple(ids)
 if key in dO:
  return dO[key]
 result=af(list(ids));dO[key]=result
 return result
def af(ids):
 freq=iI(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=cO(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cM(ids)
 cm=float(cM(ids,alphabet_mode="tetraesc")[
  "total"])
 dG=float(cM(ids,alphabet_mode="triesc")[
  "total"])
 du=float(cM(ids,alphabet_mode="duoesc")[
  "total"])
 eJ=float(cM(ids,alphabet_mode="unesc")["total"
  ])
 ha=float(cM(ids,alphabet_mode="nonesc")["total"]
  )
 ew=float(cM(ids,alphabet_mode="octesc")[
  "total"])
 dF=float(cM(ids,alphabet_mode="septesc")[
  "total"])
 hn=float(cM(ids,alphabet_mode="senesc")["total"]
  )
 fA=float(hk(ids)["total"])
 cP=float(dD(ids)["total"])
 fI=float(hw(ids)["total"])
 e9=float(gK(ids)["total"])
 gz=float(ic(ids)["total"])
 mV=float(pp(ids)["total"]);i0=float(lm(ids)["total"])
 jg=float(lC(ids)["total"])
 i4=float(lx(ids)["total"]);pv=float(ry(ids)["total"])
 ms=float(o1(ids)["total"]);kN=float(mT(ids)["total"])
 lK=float(n2(ids)["total"]);lO=float(n4(ids)["total"])
 lv=float(nD(ids)["total"]);nz=float(p8(ids)["total"])
 qc=float(r1(ids)["total"]);gw=float(h9(ids)["total"])
 oa=float(qN(ids)["total"])
 gq=float(h4(ids)["total"])
 gs=float(h6(ids)["total"])
 gr=float(h5(ids)["total"])
 gv=float(h8(ids)["total"])
 go=float(h0(ids)["total"])
 gp=float(h3(ids)["total"])
 gu=float(h7(ids)["total"])
 lS=float(n9(ids)["total"]);n8=float(qL(ids)["total"])
 n5=float(qI(ids)["total"]);mX=float(pr(ids)["total"])
 mW=float(pq(ids)["total"]);mR=float(pn(ids)["total"])
 n6=float(qJ(ids)["total"]);ny=float(p7(ids)["total"])
 og=float(qP(ids)["total"]);l8=float(oM(ids)["total"])
 m5=float(pB(ids)["total"]);l9=float(oN(ids)["total"])
 mf=float(oT(ids)["total"]);nH=float(qd(ids)["total"])
 oL=float(qX(ids)["total"]);kd=float(mr(ids)["total"])
 nY=float(qC(ids)["total"])
 ho=float(je(ids)["total"])
 od=float(qO(ids)["total"]);lT=float(oe(ids)["total"])
 kH=float(mS(ids)["total"]);qM=float(sB(ids)["total"])
 ik=float(j0(ids)["total"]);nl=float(pO(ids)["total"])
 ej=float(e5(ids,0.5)[0])if n else 0.0
 iW=float(k2(ids)["total"])
 k3=float(nj(ids)["total"]);k0=float(ng(ids)["total"])
 nf=float(pK(ids)["total"]);k1=float(nh(ids)["total"])
 ni=float(pM(ids)["total"])
 hs=float(jj(ids)["total"])
 ne=float(pH(ids)["total"]);lU=float(oh(ids)["total"])
 gB=float(ij(ids)["total"])
 fa=float(gM(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rh=ki(ids)
 pm_c=rW(ids);gol=iK(ids);rans_c=nG(ids);tans_c=nX(ids)
 m4,_,_=gX(freq)
 kO=float(sum(f*m4[x]for x,f in freq.items()))
 fF=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 rz=n*h_bits;_,pJ=rD(ids);bwt=oS(ids);ppm=qa(ids)
 ctw=o2(ids);rep=eA(ids);dmc=o8(ids)
 k4=float(nk(ids)["total"])
 hd=[("pentadecary",b_lz),("tetradecary",cm),(
  "tridecary",dG),("duodecary",du),("undecary",
  eJ),("nonary",ha),("octonary",ew),(
  "septenary",dF),("senary",hn),("quinary",
  fA),("quaternary",cP),("ternary",fI
  ),("decimal",e9),("binary",gz),("hex",mV),(
  "octal",i0),("shell",jg),("regex",i4),("js",
  pv),("css",ms),("hent",kN),("uesc",lK),(
  "utf7",lO),("puny",lv),("pct",nz),("qp",qc
  ),("base91",gw),("z85",oa),("base45",gq),(
  "base62",gs),("base58",gr),("base85",gv),
  ("base16",go),("base32",gp),("base64",gu)
  ,("yenc",lS),("xxe",n8),("uue",n5),("hqx",
  mX),("hog",mW),("grp",mR),("wad",n6),("pak"
  ,ny),("zoo",og),("arc",l8),("lha",m5),(
  "arj",l9),("cab",mf),("rar",nH),("ar",oL),(
  "cpio",kd),("tar",nY),("7z",ho),("zip",
  od),("zlib",lT),("gzip",kH),("xz",qM),(
  "bzip2",ik),("lzx",nl),("lznt1",iW),("lzrw",
  k3),("lzjb",k0),("lzf",nf),("lzma",k1),(
  "lzo",ni),("snappy",hs),("lz4",ne),("zstd",
  lU),("brotli",gB),("deflate",fa),("lzss",
  k4),("lzw",float(pN(ids)["total"])),("lz77",k4),(
  "adaptive_huffman",float(e6(ids))),("elias_delta",float(
  rh["totals"]["delta"])),("elias_gamma",float(rh["totals"][
  "gamma"])),("elias_omega",float(rh["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",kO),("shannon_length",fF),("fixed_length",
  float(n*mg(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",rz),("arithmetic_terminated",rz+2 if n
  else 0.0),("adaptive_arithmetic",ej),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",pJ)]
 io=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hd)
 elems=core["elements"];counts=core["counts"];na=counts.get("literal",0)
 rep_n=0;kq=0;sm=na;g4=core["archive_blocks"]
 eH=core["extra_n"];q2=core["chunks"]
 def nU(vals):
  return(r12(rL(vals)),r12(nq(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(rX(vals)))
 def mz(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def j8(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];pD=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 rB=sorted(pD,key=lambda r:(-r[1],repr(r[0])))[:10]
 kW=sorted(pD,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mg(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 lE=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "p_chars",split["p_chars"]),("pentadecary_digit_chars",split[
  "pentadecary_digit_chars"]),("backslash_chars",split["backslash_chars"]
  ),("tetradecary_digit_chars",split["tetradecary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 sf=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];il=[e[6]for e in elems]
 fz=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-rz),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),sm,na,rep_n,kq,q2,
  g4,eH,n,r12(ratio(sm,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kq,sm)),nU(ml_vals),nU(of_vals)
  ,nU(il),mz(ml_vals),mz(of_vals),mz
  (core["rep_slots"]),mz([e[2]for e in elems]),lE,(core[
  "wlit"],core["chunk_size"],core["window"]),(q2,g4,
  eH),(sm,q2,n),tuple(rB),tuple(kW),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sf,j8((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),j8((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",q2,q2),("header_block",g4,q2),(
  "extra_block",eH,q2),("token",sm,sm),(
  "literal",na,sm),("rep_match",rep_n,sm),(
  "explicit_match",kq,sm),("match",rep_n+kq,sm)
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
 jm=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 i2,prev=[],None
 for k in ks:
  pc=cM(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rb=(0.0,)*6
  else:
   rb=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  i2.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rb);prev=vals
 ck=(fz,io,jm,tuple(
  i2))
 primary=per_token
 def jn(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cM(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def j1(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 hy=[jn("line_76",line_size=76),jn("line_72",
  line_size=72),jn("no_wrapping",line_size=0),jn(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jn
  ("minimal_pentadecary",alphabet_mode="minimal"),jn(
  "tetradecary_escape",alphabet_mode="tetraesc"),jn(
  "tridecary_escape",alphabet_mode="triesc"),jn(
  "duodecary_escape",alphabet_mode="duoesc"),jn(
  "undecary_escape",alphabet_mode="unesc"),jn("nonary_escape",
  alphabet_mode="nonesc"),jn("octonary_escape",alphabet_mode=
  "octesc"),jn("septenary_escape",alphabet_mode="septesc"),
  jn("senary_escape",alphabet_mode="senesc"),jn(
  "quinary_escape",alphabet_mode="quinesc"),jn(
  "quaternary_escape",alphabet_mode="quatesc"),jn(
  "ternary_escape",alphabet_mode="ternesc"),jn("decimal_escape",
  alphabet_mode="descesc"),jn("decimal_entity",alphabet_mode=
  "dent"),jn("binary_escape",alphabet_mode="binesc"),jn
  ("hex_escape",alphabet_mode="hexesc"),jn("octal_escape",
  alphabet_mode="octalesc"),jn("shell_escape",alphabet_mode=
  "shellesc"),jn("regex_escape",alphabet_mode="regexesc"),
  jn("js_escape",alphabet_mode="jsesc"),jn("css_escape"
  ,alphabet_mode="cssesc"),jn("html_entity",alphabet_mode="hent"
  ),jn("chr_printable",alphabet_mode="chrprint"),jn(
  "checksum_double_sha256",alphabet_mode="check"),jn("lf",
  line_mode="lf"),jn("longer_label",label_mode="longer"),
  jn("no_header_footer",container_mode="no_header_footer"),
  jn("header_footer_excluded",container_mode=
  "header_footer_excluded"),jn("crlfs_excluded",container_mode=
  "crlfs_excluded"),jn("container_excluded",container_mode=
  "data_only"),jn("data_8bit",data_mode="byte8"),jn(
  "data_utf8_newline",data_mode="utf8"),jn("data_dictionary",
  data_mode="dictionary"),jn("reversed",list(reversed(ids))),
  jn("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jn("hapax_removed",[x for x in ids if x not in hapax]),
  jn("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  hy.append(jn(f"cap_{cap_k}_overflow",j1(
   cap_k)))
 half=n//2
 rS=[jn("first_half",ids[:half]),jn("second_half",
  ids[half:]),jn("even_positions",ids[1::2]),jn(
  "odd_positions",ids[0::2])]
 if hapax:
  mC=ga(hapax)[0];o9=[x for x in ids if x!=mC]
 else:
  o9=list(ids)
 rf=[]
 for x in ids:
  rf.append(x)
  if x in hapax:
   rf.append(x)
 jc=[jn("drop_one_hapax_type",o9),jn(
  "duplicate_hapax",rf)]
 variants=(tuple(hy),tuple(rS),tuple(jc))
 sgt=sh(freq)if n else{"h":0.0,"p0":0.0}
 qv=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=lz(freq)[0];katz_h=gY(freq)[0];jm_h=km(jm_qs(freqs))
 kn_h,mkn_h,_=kT(freq);wb_h,n7,_=lQ(freq)
 rl,ql,sd_b=do(ids);huff_l=ratio(kO,n)
 nP=ratio(fF,n);ro=float(mg(v))if v>1 else 0.0
 hV=(e5(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(pJ,n)
 lz_c=len(kZ(ids)["phrases"]);rF=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 rY=ratio(sum(ppm["escape_counts"].values()),n)
 rl=[("pentadecary",ratio(b_lz,n)*ln2),("tetradecary",ratio(
  cm,n)*ln2),("tridecary",ratio(dG,n)*ln2),(
  "duodecary",ratio(du,n)*ln2),("undecary",ratio(
  eJ,n)*ln2),("nonary",ratio(ha,n)*ln2),("octonary"
  ,ratio(ew,n)*ln2),("septenary",ratio(dF,n)*ln2
  ),("senary",ratio(hn,n)*ln2),("quinary",ratio(fA,n
  )*ln2),("quaternary",ratio(cP,n)*ln2),("ternary",ratio(
  fI,n)*ln2),("decimal",ratio(e9,n)*ln2),("binary",
  ratio(gz,n)*ln2),("hex",ratio(mV,n)*ln2),("octal",
  ratio(i0,n)*ln2),("shell",ratio(jg,n)*ln2),("regex",
  ratio(i4,n)*ln2),("js",ratio(pv,n)*ln2),("css",ratio(
  ms,n)*ln2),("hent",ratio(kN,n)*ln2),("uesc",ratio(
  lK,n)*ln2),("utf7",ratio(lO,n)*ln2),("puny",ratio(
  lv,n)*ln2),("pct",ratio(nz,n)*ln2),("qp",ratio(qc,
  n)*ln2),("base91",ratio(gw,n)*ln2),("z85",ratio(oa,n)*
  ln2),("base45",ratio(gq,n)*ln2),("base62",ratio(gs,
  n)*ln2),("base58",ratio(gr,n)*ln2),("base85",ratio(
  gv,n)*ln2),("base16",ratio(go,n)*ln2),("base32",
  ratio(gp,n)*ln2),("base64",ratio(gu,n)*ln2),("yenc"
  ,ratio(lS,n)*ln2),("xxe",ratio(n8,n)*ln2),("uue",ratio(
  n5,n)*ln2),("hqx",ratio(mX,n)*ln2),("hog",ratio(mW
  ,n)*ln2),("grp",ratio(mR,n)*ln2),("wad",ratio(n6,n)*ln2),
  ("pak",ratio(ny,n)*ln2),("zoo",ratio(og,n)*ln2),("arc",
  ratio(l8,n)*ln2),("lha",ratio(m5,n)*ln2),("arj",ratio(
  l9,n)*ln2),("cab",ratio(mf,n)*ln2),("rar",ratio(nH
  ,n)*ln2),("ar",ratio(oL,n)*ln2),("cpio",ratio(kd,n)*ln2),
  ("tar",ratio(nY,n)*ln2),("7z",ratio(ho,n)*ln2),("zip",
  ratio(od,n)*ln2),("zlib",ratio(lT,n)*ln2),("gzip",ratio(
  kH,n)*ln2),("xz",ratio(qM,n)*ln2),("bzip2",ratio(
  ik,n)*ln2),("lzx",ratio(nl,n)*ln2),("lznt1",ratio(
  iW,n)*ln2),("lzrw",ratio(k3,n)*ln2),("lzjb",ratio(
  k0,n)*ln2),("lzf",ratio(nf,n)*ln2),("lzma",ratio(
  k1,n)*ln2),("lzo",ratio(ni,n)*ln2),("snappy",ratio(
  hs,n)*ln2),("lz4",ratio(ne,n)*ln2),("zstd",ratio(
  lU,n)*ln2),("brotli",ratio(gB,n)*ln2),("deflate",
  ratio(fa,n)*ln2),("lzss",ratio(k4,n)*ln2),("lzw",
  ratio(pN(ids)["total"],n)*ln2),("lz77",ratio(k4,n)*ln2),(
  "adaptive_huffman",ratio(e6(ids),n)*ln2),("elias_delta",
  ratio(rh["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rh[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rh["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",rY),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",rF),(
  "huffman",huff_l*ln2),("shannon_length",nP*ln2),("fixed_length",
  ro*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(rz+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  hV*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qv),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  n7),("perks",gN(freqs,ratio(1,v))[0]),("laplace",
  gN(freqs,1.0)[0]),("jeffreys",gN(freqs,0.5)[0]),(
  "wolpert_wolf",gN(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",rQ(freqs)["primary"])]+rl
 lw={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sg=sd_b/ln2;entropy_comp=[]
 for label,val in rl:
  val_b=val if label in lw else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sg)),r12(ratio(val_b-per_token,sg))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in ql]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];o3=mt=q8=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);o3+=ratio(count,v)
  mt+=ratio(k*count,n)
  mP=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);q8+=mP
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  pI=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=pI
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   o3),r12(mt),r12(mP),r12(q8),r12(pI),r12
   (cum_lz),r12(rL([occ_lengths[i]for i in idx])),r12(rL([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  q8+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(rL([occ_lengths[i
  ]for i in gt_idx])),r12(rL([first_pos[x]for x in gt]))))
 mq=(h_bits,per_token)
 gO=ga(x for x,f in freq.items()if f>=3);per_id=[]
 r4,r3={},{}
 for ident in gO:
  f=freq[ident];p=ratio(f,n);nN= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;rT=list(ids);rT.remove(ident)
  qG=[x for x in ids if x!=ident]
  def leave(seq):
   qt=iI(seq)
   hb=(cO(qt)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cM(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mq):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,p1=leave(rT);typ,qF=leave(qG)
  r4[ident]=qF[1]-mq[1];r3[ident]=p1[1]-mq[1]
  jV=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(nN),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(jV),r12(ratio(jV,b_lz)))+occ+typ)
 if gO:
  mb=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  qY=[ga(x for x in gO if test(r4[x]))for
   test in mb]
  mF=sorted(gO,key=lambda x:(-freq[x],repr(x)))
  pa=sorted(gO,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(r4[x]),r12(r3[x])
    )
  eligible=(len(gO),stats4([r4[x]for x in gO]),
   stats4([r3[x]for x in gO]),[(len(bd),bd)for bd in
   qY],[entry(x)for x in mF[:10]],[entry(x)for x in pa[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nq(vals)),r12(rX(vals))]
  bands={"above_mean":ga(x for x,f in freq.items()if f*v>n),
   "at_mean":ga(x for x,f in freq.items()if f*v==n),
   "below_mean":ga(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"pentadecary":ck,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def lJ(ids):
 freq=iI(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def mA():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def it():
 out=[]
 for text in mA():
  out+=re.findall(r"analyze_results identifier-pentadecary-escape",text,
   flags=re.IGNORECASE)
 return out
def dt():
 return sum(len(re.findall(r"identifier-pentadecary-escape",t,flags=re.
  IGNORECASE))for t in mA())
def test_analyze_results_identifier_pentadecary_escape_total():
 ids=cj();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_pentadecary_escape_maximum():
 ids=cj()
 assert max(iI(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gn(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_pentadecary_escape_minimum():
 ids=cj()
 assert min(iI(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gn(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_pentadecary_escape_plugin():
 r0=bB(cj())
 assert r0["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_pentadecary_escape_primary():
 r0=bB(cj())
 assert r0["pentadecary"]==EXPECTED_PENTADECARY
 assert r0["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_PENTADECARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","p_chars",
  "pentadecary_digit_chars","backslash_chars","tetradecary_digit_chars",
  "x_chars","octal_digit_chars","hex_digit_chars","other_body_chars",
  "line_crlfs","final_crlf","footer","footer_crlf",]
 assert prim[29][0][1]==216;assert prim[29][1][1]==16
 assert prim[29][2][1]==8*prim[42][22][7][1]
 assert prim[29][3][1]==8*prim[42][22][8][1]
 assert prim[29][4][1]==8*prim[42][22][9][1];assert prim[29][5][1]==0
 assert prim[29][6][1]==0;assert prim[29][7][1]==0;assert prim[29][8][1]==0
 assert prim[29][9][1]==0;assert prim[29][10][1]==16*prim[42][22][4][1]
 assert prim[29][11][1]==16;assert prim[29][12][1]==200;assert prim[29][13][1]==16
 assert prim[42][22][3][1]==5*prim[42][23]
 assert prim[42][22][19][1]==prim[42][22][3][1]
 assert prim[42][22][5][1]==prim[42][23];assert prim[42][22][7][1]==prim[42][23]
 assert prim[42][22][8][1]==3*prim[42][23];assert prim[42][22][9][1]==prim[42][23]
 assert prim[42][22][10][1]==0;assert prim[42][22][11][1]==0
 assert prim[42][22][12][1]==0;assert prim[42][22][16][1]==0
 assert sum(prim[42][22][17][1])==3*prim[42][23];assert len(prim[42][22][17][1])==15
 assert prim[42][22][20]==("total_digit_count",3*prim[42][23]);assert prim[0]%8==0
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_PENTADECARY[1])==94
 assert EXPECTED_PENTADECARY[1][0][0]=="pentadecary"
 assert EXPECTED_PENTADECARY[1][1][0]=="tetradecary"
 assert EXPECTED_PENTADECARY[1][2][0]=="tridecary"
 assert EXPECTED_PENTADECARY[1][3][0]=="duodecary"
 assert EXPECTED_PENTADECARY[1][4][0]=="undecary"
 assert EXPECTED_PENTADECARY[1][5][0]=="nonary"
 assert EXPECTED_PENTADECARY[1][6][0]=="octonary"
 assert EXPECTED_PENTADECARY[1][7][0]=="septenary"
 assert EXPECTED_PENTADECARY[1][8][0]=="senary"
 assert EXPECTED_PENTADECARY[1][9][0]=="quinary"
 assert EXPECTED_PENTADECARY[1][10][0]=="quaternary"
 assert EXPECTED_PENTADECARY[1][11][0]=="ternary"
 assert EXPECTED_PENTADECARY[1][12][0]=="decimal"
 assert EXPECTED_PENTADECARY[1][13][0]=="binary"
 assert EXPECTED_PENTADECARY[1][14][0]=="hex"
 assert EXPECTED_PENTADECARY[1][15][0]=="octal"
 assert EXPECTED_PENTADECARY[1][16][0]=="shell"
 assert EXPECTED_PENTADECARY[1][17][0]=="regex"
 assert EXPECTED_PENTADECARY[1][18][0]=="js"
 assert EXPECTED_PENTADECARY[1][19][0]=="css"
 assert EXPECTED_PENTADECARY[1][20][0]=="hent"
 assert EXPECTED_PENTADECARY[1][21][0]=="uesc"
 assert EXPECTED_PENTADECARY[1][22][0]=="utf7"
 assert EXPECTED_PENTADECARY[1][23][0]=="puny"
 assert EXPECTED_PENTADECARY[1][24][0]=="pct"
 assert EXPECTED_PENTADECARY[1][25][0]=="qp"
 assert EXPECTED_PENTADECARY[1][26][0]=="base91"
 assert EXPECTED_PENTADECARY[1][27][0]=="z85"
 assert EXPECTED_PENTADECARY[1][28][0]=="base45"
 assert EXPECTED_PENTADECARY[1][29][0]=="base62"
 assert EXPECTED_PENTADECARY[1][30][0]=="base58"
 assert EXPECTED_PENTADECARY[1][31][0]=="base85"
 assert EXPECTED_PENTADECARY[1][32][0]=="base16"
 assert EXPECTED_PENTADECARY[1][33][0]=="base32"
 assert EXPECTED_PENTADECARY[1][34][0]=="base64"
 assert EXPECTED_PENTADECARY[1][35][0]=="yenc"
 assert EXPECTED_PENTADECARY[1][36][0]=="xxe"
 assert EXPECTED_PENTADECARY[1][37][0]=="uue"
 assert EXPECTED_PENTADECARY[1][38][0]=="hqx"
 assert EXPECTED_PENTADECARY[1][39][0]=="hog"
 assert EXPECTED_PENTADECARY[1][40][0]=="grp"
 assert EXPECTED_PENTADECARY[1][41][0]=="wad"
 assert EXPECTED_PENTADECARY[1][42][0]=="pak"
 assert EXPECTED_PENTADECARY[1][43][0]=="zoo"
 assert EXPECTED_PENTADECARY[1][44][0]=="arc"
 assert EXPECTED_PENTADECARY[1][45][0]=="lha"
 assert EXPECTED_PENTADECARY[1][46][0]=="arj"
 assert EXPECTED_PENTADECARY[1][47][0]=="cab"
 assert EXPECTED_PENTADECARY[1][48][0]=="rar"
 assert EXPECTED_PENTADECARY[1][49][0]=="ar"
 assert EXPECTED_PENTADECARY[1][50][0]=="cpio"
 assert EXPECTED_PENTADECARY[1][51][0]=="tar"
 assert EXPECTED_PENTADECARY[1][52][0]=="7z"
 assert EXPECTED_PENTADECARY[1][53][0]=="zip"
 assert EXPECTED_PENTADECARY[1][54][0]=="zlib"
 assert EXPECTED_PENTADECARY[1][55][0]=="gzip";assert prim[42][22][7][0]=="p_count"
 assert prim[42][22][8][0]=="pentadecary_digit_count"
 assert prim[42][22][9][0]=="backslash_count"
 assert prim[42][22][10][0]=="tetradecary_digit_count"
 assert prim[42][22][11][0]=="x_count"
 assert prim[42][22][12][0]=="octal_digit_count"
 assert prim[42][22][13][0]=="first_escape_pos";assert prim[42][22][13][1]==0
 assert prim[42][22][16][0]=="hex_digit_count"
 assert prim[42][22][17][0]=="digit_distribution"
 assert sum(prim[42][22][17][1])==prim[42][22][20][1]
 assert prim[42][22][18][0]=="other_body_chars";assert prim[42][22][18][1]==0
 assert prim[42][22][19]==("body_chars",5*prim[42][23])
 assert prim[42][22][14][0]=="max_line_len"
 assert prim[42][22][15][0]=="mean_line_len";assert 0<prim[42][22][14][1]<=64
 assert 0<prim[42][22][15][1]<=prim[42][22][14][1]
 assert prim[42][22][4][1]==prim[42][22][2][1]-1
 assert EXPECTED_PENTADECARY[1][56][0]=="xz"
 for row in EXPECTED_PENTADECARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_PENTADECARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_pentadecary_escape_prefix():
 rows=EXPECTED_PENTADECARY[3];prim=EXPECTED_PENTADECARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_pentadecary_escape_variants():
 r0=bB(cj())
 assert r0["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==44
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_pentadecary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_pentadecary_escape_comp():
 r0=bB(cj())
 assert r0["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==127
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["pentadecary",
  "tetradecary","tridecary","duodecary","undecary","nonary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert r0["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert r0["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_pentadecary_escape_spectrum():
 r0=bB(cj())
 assert r0["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_pentadecary_escape_eligible():
 r0=bB(cj())
 assert r0["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_pentadecary_escape_elig_ids():
 oP=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);oP+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(oP)==EXPECTED_ELIGIBLE[0]
 assert len(set(oP))==len(oP);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(oP);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_pentadecary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 oR=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert oR==sorted(oR)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_pentadecary_escape_summary():
 r0=bB(cj())
 assert r0["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_pentadecary_escape_bands():
 r0=bB(cj())
 assert r0["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_pentadecary_escape_top_shares():
 ids=cj();assert lJ(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_pentadecary_escape_top10():
 freq=iI(cj())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_pentadecary_escape_bottom10():
 freq=iI(cj())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_pentadecary_escape_dist():
 freq=iI(cj())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_pentadecary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rc(1)+gamma)<1e-9
 assert abs(qE(1)-math.pi**2/6)<1e-9;assert et(5)=="00101"
 assert ep(5)=="01101";assert ex(4)=="101000"
 assert bG(1)==[0];assert bG(2)==[1]
 assert bG(3)==[0,0];assert bG(4)==[1,0]
 assert dl(0)==8
 assert bp(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,
  0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bp(b"\x00","primary",64,b"\r\n")[0]==b"\\p000"
 assert bp(b"Hello","primary",64,b"\r\n")[0]==b"\\p04C\\p06B\\p073"b"\\p073\\p076"
 assert bp(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bp(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\p0\\p1\\pA\\p120"
 assert bp(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert aI(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aI(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert bp(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aI(b"\\t000\\t168\r\n","triesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aI(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bp(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bp(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bp(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bp(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bp(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bp(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bp(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\p062\\p000"
 assert aI(b"\\p000\r\n","primary",64,b"\r\n",[5])\
  ==b"\x00"
 assert aI(b"\\p04C\\p06B\r\n","primary",64,b"\r\n"
  ,[10])==b"He"
 assert aI(b"\\p120\r\n","primary",64,b"\r\n",[5])\
  ==b"\xff"
 assert aI(b"\\p121\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"\\pEEE\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"\\p00a\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"\\p00b\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"\\p00c\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"\\p00d\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"\\p00e\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"\\p00F\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"\\x000\r\n","primary",64,b"\r\n",[5])is None
 assert aI(b"p000\r\n","primary",64,b"\r\n",[4])is None
 assert aI(b"\\p00\r\n","primary",64,b"\r\n",[4])is None
 assert aI(b"\\p0\\p1\\pA\\p120\r\n","minimal",64,
  b"\r\n",[14])==b"\x00\x01\x0a\xff"
 assert aI(b"\\p00\r\n","minimal",64,b"\r\n",[4])is None
 assert aI(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aI(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert aI(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aI(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aI(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aI(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aI(b"\\8000\\8377\r\n","octesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aI(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aI(b"\\7000\\7513\r\n","septesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aI(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aI(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aI(b"\\t100111\r\n","ternesc",64,b"\r\n",[8
  ])is None
 assert bp(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aI(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bp(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aI(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aI(b"Hi&<>$'\\p062\\p000\r\n","chrprint",64
  ,b"\r\n",[17])==b"Hi&<>$'\\\x00"
 assert aI(b"\\p000 \r\n","primary",64,b"\r\n",[6])is None
 assert aI(b"\\p000\t\r\n","primary",64,b"\r\n",[6]
  )is None
 assert aI(b"\xff\\p000\r\n","primary",64,b"\r\n",[
  6])is None
 mh=bp(b"foob","check",64,b"\r\n")
 qe=aI(mh[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in mh[3]])
 assert qe[:4]==b"foob";assert len(qe)==8
 single=cM(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["pentadecary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["pentadecary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("p_count",single["data_bytes"])
 assert single["fields"][8]==("pentadecary_digit_count",3*single[
  "data_bytes"])
 assert single["fields"][9]==("backslash_count",single["data_bytes"])
 assert single["fields"][10]==("tetradecary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",3*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cM(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cM(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 pF=cM([f"x{i}"for i in range(70)]);assert pF["chunks"]==1
 assert pF["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"tetraesc"},{"alphabet_mode":"triesc"},{
  "alphabet_mode":"duoesc"},{"alphabet_mode":"unesc"},{"alphabet_mode":
  "nonesc"},{"alphabet_mode":"octesc"},{"alphabet_mode":"septesc"},{
  "alphabet_mode":"senesc"},{"alphabet_mode":"quinesc"},{"alphabet_mode":
  "quatesc"},{"alphabet_mode":"ternesc"},{"alphabet_mode":"descesc"},{
  "alphabet_mode":"dent"},{"alphabet_mode":"binesc"},{"alphabet_mode":
  "hexesc"},{"alphabet_mode":"octalesc"},{"alphabet_mode":"shellesc"},{
  "alphabet_mode":"regexesc"},{"alphabet_mode":"jsesc"},{"alphabet_mode":
  "cssesc"},{"alphabet_mode":"hent"},{"alphabet_mode":"chrprint"},{
  "alphabet_mode":"check"},{"line_mode":"lf"},{"label_mode":"longer"},{
  "container_mode":"no_header_footer"},{"container_mode":
  "header_footer_excluded"},{"container_mode":"crlfs_excluded"},{
  "container_mode":"data_only"},{"data_mode":"byte8"},{"data_mode":"utf8"
  },{"data_mode":"dictionary"}):
  assert cM(seq,**kw)["decode_ok"]is True,kw
 assert hk(seq)["decode_ok"]is True
 assert dD(seq)["decode_ok"]is True
 assert hw(seq)["decode_ok"]is True
 assert lC(seq)["decode_ok"]is True
 assert lx(seq)["decode_ok"]is True;assert ry(seq)["decode_ok"]is True
 assert o1(seq)["decode_ok"]is True;assert mT(seq)["decode_ok"]is True
 assert nD(seq)["decode_ok"]is True;assert p8(seq)["decode_ok"]is True
 assert h9(seq)["decode_ok"]is True;assert qN(seq)["decode_ok"]is True
 assert h4(seq)["decode_ok"]is True
 assert h4(seq)["decode_ok"]is True
 assert h6(seq)["decode_ok"]is True;assert qJ(seq)["decode_ok"]is True
 assert p7(seq)["decode_ok"]is True;assert oM(seq)["decode_ok"]is True
 assert oN(seq)["decode_ok"]is True;assert oT(seq)["decode_ok"]is True
 assert qd(seq)["decode_ok"]is True;assert qX(seq)["decode_ok"]is True
 assert mr(seq)["decode_ok"]is True
 assert je(seq)["decode_ok"]is True;assert qO(seq)["decode_ok"]is True
 assert oe(seq)["decode_ok"]is True;assert mS(seq)["decode_ok"]is True
 assert sB(seq)["decode_ok"]is True;assert j0(seq)["decode_ok"]is True
 assert pO(seq)["decode_ok"]is True;assert k2(seq)["decode_ok"]is True
 assert ng(seq)["decode_ok"]is True;assert pK(seq)["decode_ok"]is True
 assert nh(seq)["decode_ok"]is True;assert pM(seq)["decode_ok"]is True
 assert jj(seq)["decode_ok"]is True;assert pH(seq)["decode_ok"]is True
 assert oh(seq)["decode_ok"]is True
 assert ij(seq)["decode_ok"]is True
 assert gM(seq)["decode_ok"]is True
 assert nk(seq)["decode_ok"]is True;assert qW(seq)["decode_ok"]is True
 assert e6(seq)==qW(seq)["total"];empty=bB([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["pentadecary"][3]==()
 qh=bB(["a"]*20);assert qh["eligible"][0]==1
 assert qh["plugin"][0]==0.0;assert qh["primary"]>0.0
 nr=["a","b","a","c","a","b"];mixed=bB(nr)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert rW(seq)["decode_ok"]is True
 assert iK(seq)["decode_ok"]is True
 assert nX(seq)["decode_ok"]is True;assert nG(seq)["decode_ok"]is True
 assert ki(seq)["decode_ok"]is True;assert pN(seq)["decode_ok"]is True
def test_analyze_results_identifier_pentadecary_escape_first_last():
 ids=cj();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert it()==EXPECTED_DOC_ANCHORS
 assert dt()==EXPECTED_DOC_OCCURRENCES
