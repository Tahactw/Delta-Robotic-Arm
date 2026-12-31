"""Static parity contract (#9164): scripts/analyze_results.py identifier-icosihenary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_icosihenary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_icosihenary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_ICOSIHENARY,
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
def cA():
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
def i6(ids):
 return Counter(ids)
def gL(ids,target):
 return sorted(x for x,f in i6(ids).items()if f==target)
def nP(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sb(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sn(vals):
 if not vals:
  return 0.0
 mu=sb(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sb(vals)),r12(nP(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dc(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rD(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def q2(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sg(freqs,n=None,v=None,js=None,nB=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nB is None:
  nB=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nB):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rD(big_a+1)-sum(((f+a)/big_a)*rD(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);r6=rows[0]if rows else None
 for r in rows:
  if r6 is None or r["w"]>r6["w"]:
   r6=r
 return{"rows":rows,"primary":primary,"map":r6,"n":n,"v":v}
hY=0.5772156649015328606
def cZ(k):
 pN=sum(1/j for j in range(1,k));psi_k= -hY+pN
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 pS=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*pS
def c6(freq):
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
def dJ(ids):
 freq=i6(ids);n,v=len(ids),len(freq)
 kM=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jw=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kM],[(label,0.0)for label in
   jw],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dc(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sk=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+cZ(f))for f in freq.
  values())
 pq=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pq*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  p5=0.0
  for ident,f in freq.items():
   sx=dict(freq);sx[ident]-=1;p5+=(f/n)*dc(sx)
  nr=n*h-(n-1)*p5
 else:
  nr=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 rL=[("miller_madow",h+corr),("panzeri_treves",sk),(
  "grassberger",grassberger),("hausser_strimmer",c6(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nr)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sE=sum(1 for f in freq.values()if f>10)
 rA=sum(1 for f in freq.values()if 2<=f<=10)
 kr=(sE+rA/theta if theta>0 else float(v))
 if pq>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pq*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pq+v1/pq*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 i9=(v/pq if pq>0 else float(v))
 qM=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",kr),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  i9),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return rL,qM,sd_b
def ha(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rD(big_a+1)-sum(((f+beta)/big_a)*rD(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gb(freqs,sy):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sy>=1:
  return 0.0
 return-sum((1-sy)*(f/n)*math.log((1-sy)*(f/n))for f in freqs)
def sX(freqs,sy,split):
 base=gb(freqs,sy)
 if sy>0 and split>0:
  return base+sy*math.log(split/sy)
 return base
def mg(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sy=v1/(n+v1)if n+v1>0 else 0.0
 return(gb(freqs,sy),sX(freqs,sy,v1),sy)
def kN(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def iQ(ps,qs):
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
def kn_qs(freqs,py=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=py*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-py,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fT(freq):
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
 _,_,_,_,c1,c2,c3=fT(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lk(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kN(qs),kN(qms),lam
def hp(freq):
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
def lj(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kN(jm_qs(freqs)),hp(freq))
def pU(freq,op=5,py=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>op for f in freqs];rB=n if n_q is None else n_q
 qs=[(f-py)/rB if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sy=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sJ=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sy/sJ if sJ else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kN(qs),"alpha":alpha,"r":sy,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def ho(freq):
 raw=pU(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,op=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>op for f in freqs];rB=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rB if s and rB else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kN(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def lX(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def eZ(freq,kmax=10,q8=False,use_z=True,jH=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qo=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qo):
  q=qo[idx-1]if idx else 0;t=(qo[idx+1]if idx+1<len(qo)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qo if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jH is not None:
  b=jH;a=sb([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if q8 else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sb(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oc(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sH(freq,kmax=10,q8=False,use_z=True,jH=None,
 sy=None,py="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=eZ(freq,kmax=kmax,q8=
  q8,use_z=use_z,jH=jH)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sy is None else sy
 def pK(k):
  if py=="none":
   return float(k)
  if py=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oc(k,b)
 fstars=[pK(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kN(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jE(freq):
 raw=sH(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def c9(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hm(sY):
 items=sorted(sY.items())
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
def bK(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hO(freq):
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
def dV(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hm(freq);h_bits=dc(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def ft(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mJ(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lv(seq):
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
def r1(seq,mf=None):
 parse=lv(seq);v=(len(set(seq))if mf is None else mf)
 literal=mJ(max(v,1))
 bits=sum(mJ(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mJ(max(parse["dict_size"],1))
 return parse,float(bits)
def r3(seq):
 n=len(seq);freq=i6(seq)
 h_bits=(dc(freq)/math.log(2)if n else 0.0);parse,bits=r1(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def l5(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jC(seq):
 sent="__sentinel__";sp=set(seq)
 while sent in sp:
  sent+="_"
 return sent
def hT(ranks):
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
def b1(ranks):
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
def lL(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sD(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bL(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pj(seq,f1="first",qi=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=l5)
 if f1=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=b1([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jC(seq);ext=seq+[sent]
  if f1=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hT([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sD(last)
 if qi is not None:
  hA=list(qi)
 elif sent is not None:
  hA=[sent]+alphabet
 else:
  hA=alphabet
 mtf=lL(last,hA)
 h_mtf_bits=bL(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bL(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 mP=[];idx=primary_index
 for _ in range(m):
  mP.append(last[idx]);idx=lf[idx]
 sv=mP[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sv==ext,}
def qA(seq,nO=2,method="C",mc=True,qg=None):
 seq=list(seq);n=len(seq);sT=len(set(seq))
 sU=(sT if qg is None else qg)
 contexts={o:{}for o in range(nO+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jp=None
  for order in range(nO,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rx=contexts[order].get(ctx)
   if not rx:
    escape_counts[order]+=1
    continue
   total=sum(rx.values());distinct=len(rx);c=rx.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jp=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jp is None:
   jp= -1;prob*=(1/sU if sU>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jp)
  if mc or jp<0:
   top=nO
  else:
   top=jp
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rx=contexts[order].setdefault(ctx,Counter());rx[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nC(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pu(seq,nN=2,alpha=0.5,prior=0.5,kl=None):
 seq=list(seq);n=len(seq);sT=len(set(seq))
 sS=(sT if kl is None else kl);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sf(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nN,t)+1)]
  for ctx in path:
   sf(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*sS)if sS>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jx=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if sS>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*sS))
  mM=None;mL=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nN:
    new_pw=node["log_pe"]
   else:
    if mM is not None:
     node["sum_child"]+=(mL-mM)
    new_pw=nC(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mM,mL=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jx;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def ql(node,depth,nN=2,prior=0.5):
 if depth==nN:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def ju(seq,tie="min_repr",kE="overlap",op=2,cap=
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
  if kE=="nonoverlap":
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
  if best<op:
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
def fB(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fB(a,rules)+fB(b,rules)
def eW(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=ju(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mJ(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pA(seq,alpha0=0.5,op=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def nS(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[nS(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  b2=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=op and(not guard or b2>st["tc"][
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
def n2(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gy(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def oS(freq,m,alloc="primary"):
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
def n4(seq,m=None,alloc="primary",eG="asc",rP=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=i6(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if eG=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gy(freq)
 q=oS(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nU=(list(range(n))if rP else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nU:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rF=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rF+math.log2(x_final)
 else:
  total_bits=float(8*(rF+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qV=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qV[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qV[slot]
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
 pG=list(reversed(seq))if rP else list(seq)
 decode_ok=bool(ok and decoded==pG)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rF,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rF-len
  (stack),"decoded":decoded}
def gz(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def on(seq,table_l=None,alloc="primary",eG="asc",
 rP=False,end_state=None,hR=None,spread=2654435761):
 seq=list(seq);freq=i6(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if eG=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gy(freq)
 q=oS(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gz(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nU=(list(range(n))if rP else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nU:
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
 initial=cur;rF=sum(nb_by_pos)
 if hR is None:
  hR=r_bits
 total_bits=float(hR+rF)if n else 0.0;stack=list(emitted)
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
 pG=list(reversed(seq))if rP else list(seq)
 decode_ok=bool(ok and decoded==pG and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rF,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rF if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fK(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fJ(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fK(m)
 return q+1+(b-1 if rem<cutoff else b)
def dT(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fK(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def fY(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gy(freq)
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
def i8(ids,n3="freq_desc",rO=None,unary="zeros_one"):
 ids=list(ids);freq=i6(ids);order=fY(ids,freq,n3)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rO is not None:
  m_star=rO
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fJ(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fJ(r,m_star)for r in occ_ranks]
 codewords={x:dT(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fK(m_star);ok=True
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
def dQ(v):
 return 2*(v.bit_length()-1)+1
def dP(v):
 fl=v.bit_length()-1
 return dQ(fl+1)+fl
def dR(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fF(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def eP(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def eL(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return eP(fl+1)+suffix
def eT(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def b3(v):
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
def e2(v):
 return"0"*(v-1)+"1"
hX=(("delta",eL,dP),("gamma",
 eP,dQ),("omega",eT,dR)
 ,("fibonacci",b3,fF),("unary",e2,
 lambda v:v))
def fd(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fc(bits,pos):
 head,pos=fd(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fe(bits,pos):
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
d6={"delta":fc,"gamma":fd,"omega":
 fe}
def kK(ids,n3="freq_desc",offset=0):
 ids=list(ids);freq=i6(ids);order=fY(ids,freq,n3)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in hX:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=d6[label](bits,pos)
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
def lS(freq,limit=10,ns=False,qY=False,
 eQ=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mJ(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gy(freq);rank={x:i for i,x in enumerate(asc)}
 def sK(x):
  return-rank[x]if qY else rank[x]
 sL=[(freq[x],0,sK(x),x)for x in asc]
 sL.sort(key=lambda t:(t[0],t[1],t[2]))
 if eQ:
  queue=sorted(sL,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sL)
 for _level in range(used,1,-1):
  qv=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qv.append((a[0]+b[0],1,len(qv),(a,b)))
  merged=sL+qv
  merged.sort(key=lambda t:(t[0],-t[1]if ns else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sm(ids,limit=10,**kw):
 ids=list(ids);freq=i6(ids)
 lengths,feasible,used=lS(freq,limit,**kw);codewords={}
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
oI="\uffffNYT"
def oR(counts,distinct,lN,jd,fO):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fO is not None:
   weight=counts.get(x,0)+(fO or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jd:
  heap.append((lN,0,oI,len(distinct),("leaf",oI)))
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
def jY(seq,bitstring,distinct,width,lg,lN,
 lW,fO):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rU=(lW or fO is not None or len(counts)<v)
  root,_paths,rk=oR(counts,distinct,lN,rU,
   fO)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==oI:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(lg):
    return False,pos,len(bitstring)-pos
   symbol=lg[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rm(seq,lN=1.0,lW=False,je="id_asc",
 jN=False,ga=False,fO=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jN:
  width=mJ(v+1)
 else:
  width=mJ(v)
 if je=="first":
  lg=[]
  for x in seq:
   if x not in lg:
    lg.append(x)
 else:
  lg=list(distinct)
 pR={x:i for i,x in enumerate(lg)};counts={};rows=[];mF=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jy=x in counts;g5=counts.get(x,0)
  if ga:
   counts[x]=g5+1
  rU=(lW or fO is not None or len(counts)<v)
  _root,paths,rk=oR(counts,distinct,lN,rU,
   fO)
  if jy:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fO is not None or jy or ga:
   code=paths[x]
   if jy:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qn=paths[oI];fixed=format(pR[x],"b").zfill(width)if width else""
   code=qn+fixed;split[0]+=len(qn);split[1]+=width
  if not jy:
   first_bits[x]=len(code)
  cum+=len(code);mF.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jy,g5,code,len(code),cum))
  if not ga:
   counts[x]=g5+1
 bitstring="".join(mF)
 fN=(lW or fO is not None or len(counts)<v)
 _root,final_paths,final_depths=oR(counts,distinct,lN,
  fN,fO)
 if ga:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=jY(seq,bitstring,distinct,width,
   lg,lN,lW,fO)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fu(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mJ(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;rS=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,oI,v,nyt))
  rS(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pn=c1 or c2
   if pn:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pn))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def ka(seq,i,window,max_len,overlap,jK):
 n=len(seq);pf,best_d=0,0;r8=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=r8 if overlap else min(r8,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pf or(jK and ell==pf and ell>0):
   pf,best_d=ell,d
   if pf==r8 and not jK:
    break
 return pf,best_d
def nJ(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jK=False,hr=True,lI=True,fR=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mJ(v)if v>1 else 0;lt=(1 if hr else 0)+width
 mV=mJ(window)if window>1 else 0
 pW=mJ(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,rj=ka(seq,i+1,window,max_len,overlap,jK
    )
   if pD>=ell+1:
    hd=True
  if hd:
   charge=lt;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lI else 0)+mV+pW);cum+=charge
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
def gr(seq,order):
 freq=i6(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gy(freq)
def lB(codes,initial,offset=0,cap=None,pl=None,lJ=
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
  out.extend(cur);skip=(lJ is not None and len(prev)>=lJ)
  if not skip:
   if cap is not None and pl=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pl=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qc(seq,order="sorted",offset=0,cap=None,pl=None,
 lJ=None,mh="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gr(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lJ is not None and len(w)>=lJ:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pl=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pl=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rl,se in raw:
  if mh=="fixed_final":
   width=mJ(max(2,final_size))
  elif mh=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mJ(vv))
  elif mh=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mJ(se+1))
  else:
   width=max(1,mJ(se))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,se),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,se))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lB([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pl=pl,lJ=lJ)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bD(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);md=limit if feasible else mJ(m)
 order={x:i for i,x in enumerate(alphabet)}
 sL=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sL)
 for _level in range(md,1,-1):
  qv=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qv.append((a[0]+b[0],1,len(qv),(a,b)))
  queue=sorted(sL+qv,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def j1(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def g9(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jK=False,header_mode="primary",iT=4,qe=15,
 pJ=False,k1=False,pm=False,ht=False,
 cw=None):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ht:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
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
 if pm:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bD(freq,alphabet,qe)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=j1(lengths,alphabet)
  p3={x:codes[x]for x in ll_alphabet if x in codes}
  kJ={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pJ:
   w_ll=mJ(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bD(ll_freq,ll_alphabet,qe)
  if k1:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bD(dist_freq,dist_alphabet,qe)
  p3=j1(ll_lengths,ll_alphabet)
  kJ=j1(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pm:
  header=3+iT*len(alphabet)
 else:
  lu=(len(ll_alphabet)if cw is None else
   cw)
  header=(3+iT*lu+iT*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;km=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   km.append(p3[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);km.append(p3[("len",ell)])
   km.append(kJ[arg])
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
 km.append(p3[("eob",)]);bits="".join(km)
 rev_ll={c:x for x,c in p3.items()}
 qK={c:x for x,c in kJ.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qK),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qK:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qK[hit_d]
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
def dk(seq,pos,fG,mode):
 if mode=="single":
  return 0
 if fG:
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
  if fG:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bR(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def iJ(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jK=False,g4="primary",n8=4,iT=4
 ,header_mode="primary",qe=15,ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ht:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 g3=[];sl=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sl.append((start,arg))
  else:
   og=sl[0][0]if sl else start
   g3.append((og,list(sl),ell,arg));sl=[]
 if sl:
  g3.append((sl[0][0],list(sl),0,0))
 n_ctx=bR(g4);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fG=True
 for _start,lits,_ell,_d in g3:
  for pos1,sym in lits:
   ctx=dk(seq,pos1-1,fG,g4);fG=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bD(lit_freq[c],distinct,64 if qe is
  None else qe)for c in range(n_ctx)]
 nx=[j1(lit_lengths[c],distinct)for c in range(n_ctx)]
 mO=sorted({(len(lits),ell)for _s,lits,ell,_d in g3})
 cmd_alphabet=mO+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in g3:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bD(cmd_freq,cmd_alphabet,64 if qe is
  None else qe)
 mN=j1(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(n8)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*n8;explicit=0;g1=[]
 for _s,_lits,ell,d in g3:
  if not ell:
   g1.append(None)
   continue
  if n8 and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;g1.append(sym)
  if n8:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:n8]
 dist_lengths=bD(dist_freq,dist_alphabet,64 if qe
  is None else qe)
 kJ=j1(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+iT*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;km=[]
 for idx,(start,lits,ell,d)in enumerate(g3,1):
  pair=(len(lits),ell);rv=cmd_lengths[pair];km.append(mN[pair])
  p1=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   p1.append(ln);km.append(nx[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pz=0
  if ell:
   sym_d=g1[idx-1];pz=dist_lengths[sym_d]
   km.append(kJ[sym_d]);kD=start+len(lits)
   for j in range(ell):
    allocated[kD-1+j]+=(rv+pz)/ell
    covered_counts[seq[kD-1+j]]+=1
  charge=rv+sum(p1)+pz;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rv,
   pz,tuple(p1),sum(p1),charge,payload))
  g6=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);g6+=seq[cs-1:cs-1+ell]
  for x in set(g6):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 km.append(mN[("eob",)]);bits="".join(km)
 sz={c:x for x,c in mN.items()}
 sA=[{c:x for x,c in codes.items()}for codes in nx]
 qK={c:x for x,c in kJ.items()}
 r7=max((len(c)for c in sz),default=0)
 r9=[max((len(c)for c in rev),default=0)for rev in sA]
 qf=max((len(c)for c in qK),default=0)
 def qF(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;px=[];co=True
 while True:
  sym,pos2=qF(sz,pos,r7)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if g4=="single":
    ctx=0
   elif co:
    base=0;ctx=(2*base+(len(decoded)%2)if g4=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if g4=="primary":
     ctx=base
    elif g4=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   co=False;lit,pos2=qF(sA[ctx],pos,r9[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qF(qK,pos,qf)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(px):
     ok=False
     break
    d=px[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if n8:
    px=[d]+[x for x in px if x!=d];px=px[:n8]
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
def j3(sY,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 sO=sum(sY.get(x,0)for x in alphabet)
 if rest<=0 or sO<=0:
  return q
 raw={x:rest*sY.get(x,0)/sO for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-sY.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oH(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jK=False,n8=3,fse_l=4096,hs="fse",
 iT=4,header_mode="primary",qe=15,ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ht:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qS=[];sl=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sl.append((start,arg))
  else:
   oi=sl[0][0]if sl else start
   qS.append((oi,list(sl),ell,arg));sl=[]
 if sl:
  qS.append((sl[0][0],list(sl),0,0))
 fP=[];jh=[]
 for _s,lits,_ell,_d in qS:
  for pos1,sym in lits:
   fP.append(pos1);jh.append(sym)
 lit_n=len(jh);lit_freq=Counter(jh);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=j3(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,64 if qe is
   None else qe)
  for pos1,sym in zip(fP,jh):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  i7=list(jh);fse_ok=True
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
   x=jh[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fP[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;i7=[]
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
   i7.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and i7==jh and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qS})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qS);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qS if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qS if ell);ring=[]
 ring_hits=[0]*n8;explicit=0;repeat_n=0;lZ=[]
 for _s,_lits,ell,d in qS:
  if not ell:
   lZ.append(None)
   continue
  if n8 and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  lZ.append(sym)
  if n8:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:n8]
 lQ={s for s in lZ if s}
 of_alphabet=([("R",k+1)for k in range(n8)if("R",k+1)in lQ
  ]+sorted((s for s in lQ if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in lZ if s)
 limit=64 if qe is None else qe
 ll_lengths=bD(ll_freq,ll_alphabet,limit)
 ml_lengths=bD(ml_freq,ml_alphabet,limit)
 of_lengths=bD(of_freq,of_alphabet,limit)
 p3=j1(ll_lengths,ll_alphabet)
 qh=j1(ml_lengths,ml_alphabet)
 qr=j1(of_lengths,of_alphabet)
 ct=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+iT*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*ct)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qQ=0;kG=0;km=[];iZ=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qS,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=lZ[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+iZ
  if ell:
   kD=start+ll
   for j in range(ell):
    allocated[kD-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kD-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;kG+=charge
  qQ+=ll_len+ml_len+of_len;km.append(p3[ll])
  if ell:
   km.append(qh[ell]);km.append(qr[of_sym])
  kB=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kB,lit_nb,ll_len,ml_len,
   of_len,charge,kG))
  g6=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;g6+=seq[cs-1:cs-1+ell]
  for x in set(g6):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qQ+=eob_len;km.append(p3[("eob",)])
 bits="".join(km);payload=lit_bits+qQ
 rev_ll={c:x for x,c in p3.items()};rev_ml={c:x for x,c in qh.items()}
 rev_of={c:x for x,c in qr.items()}
 def qF(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nz=list(i7);pos=0;ok=fse_ok;px=[]
 while ok:
  sym,pos2=qF(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nz):
   ok=False
   break
  decoded.extend(nz[:ll]);nz=nz[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qF(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qF(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(px):
    ok=False
    break
   d=px[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if n8:
   px=[d]+[x for x in px if x!=d];px=px[:n8]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nz and pos==qQ==len(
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
def p6(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jK=False,hC=16,hs="fixed",l8=
 8,header_mode="primary",ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 width_v=max(1,mJ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ht:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qS=[];sl=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sl.append((start,arg))
  else:
   oi=sl[0][0]if sl else start
   qS.append((oi,list(sl),ell,arg));sl=[]
 if sl:
  qS.append((sl[0][0],list(sl),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qS for _p,sym in lits)
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nc(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kG=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qS,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*nc(ll);ml_ext=8*nc(ell-4)if ell else 0
  qt=hC if ell else 0
  charge=(l8+ll_ext+ml_ext+qt+lit_bits);kG+=charge
  split["token"]+=l8;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qt;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kD=start+ll;per=(l8+ll_ext+ml_ext+qt)/ell
   for j in range(ell):
    allocated[kD-1+j]+=per;covered_counts[seq[kD-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,l8,lit_bits,ll_ext,ml_ext,
   qt,charge,kG))
  g6=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;g6+=seq[cs-1:cs-1+ell]
  for x in set(g6):
   covering_counts[x]+=1
 payload=kG;decoded=[]
 nz=[sym for _s,lits,_e,_d in qS for _p,sym in lits];ok=True
 for _start,lits,ell,d in qS:
  ll=len(lits)
  if ll>len(nz):
   ok=False
   break
  decoded.extend(nz[:ll]);nz=nz[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nz)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jI(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jK=False,mQ="cheapest",hs="fixed",
 fV="primary",qZ="primary",ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 width_v=max(1,mJ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ht:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 m4=[];sl=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sl.append((start,arg))
  else:
   if sl:
    m4.append((sl[0][0],list(sl),0,0));sl=[]
   m4.append((start,[],ell,arg))
 if sl:
  m4.append((sl[0][0],list(sl),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in m4 for _p,sym in lits)
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def om(ll):
  if qZ=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def iO(ell,d):
  if mQ=="copy2":
   return 24,"copy_2"
  if mQ=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fV!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kG=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(m4,1):
  if lits:
   ll=len(lits);tag=8*om(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kG+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kG))
   g6=[sym for _p,sym in lits]
  else:
   charge,label=iO(ell,d);kG+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kG))
   g6=seq[start-1:start-1+ell]
  for x in set(g6):
   covering_counts[x]+=1
 payload=kG;decoded=[]
 nz=[sym for _s,lits,_e,_d in m4 for _p,sym in lits];ok=True
 for _start,lits,ell,d in m4:
  ll=len(lits)
  if ll>len(nz):
   ok=False
   break
  decoded.extend(nz[:ll]);nz=nz[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nz)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qb(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jK=False,mQ="cheapest",hs="fixed",
 header_mode="primary",qZ="primary",ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 width_v=max(1,mJ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ht:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 m4=[];sl=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sl.append((start,arg))
  else:
   if sl:
    m4.append((sl[0][0],list(sl),0,0));sl=[]
   m4.append((start,[],ell,arg))
 if sl:
  m4.append((sl[0][0],list(sl),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in m4 for _p,sym in lits)
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def om(ll):
  if qZ=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def iO(ell,d):
  if mQ=="medium":
   return 24,"medium_copy"
  if mQ=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 k8=0
 if header_mode!="excluded":
  k8=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kG=0
 split={"header":k8//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":k8//2}
 for idx,(start,lits,ell,d)in enumerate(m4,1):
  if lits:
   ll=len(lits);tag=8*om(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kG+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kG))
   g6=[sym for _p,sym in lits]
  else:
   charge,label=iO(ell,d);kG+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kG))
   g6=seq[start-1:start-1+ell]
  for x in set(g6):
   covering_counts[x]+=1
 payload=kG;decoded=[]
 nz=[sym for _s,lits,_e,_d in m4 for _p,sym in lits];ok=True
 for _start,lits,ell,d in m4:
  ll=len(lits)
  if ll>len(nz):
   ok=False
   break
  decoded.extend(nz[:ll]);nz=nz[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=k8+payload;ok=bool(ok and decoded==seq and not nz)
 return{"total":total,"header":k8,"preamble":k8,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nG(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jK=False,qG=4,hs="fixed",header_mode=
 "primary",ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 width_v=max(1,mJ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ht:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;k7=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kG=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];n7= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;g6=[arg]
  else:
   d=arg;pX=mJ(ell)
   if qG>0 and d in ring:
    n7=ring.index(d);charge=4+pX;split["rep_match"]+=charge
   else:
    n7= -1;charge=20+pX;split["explicit_match"]+=charge
   if qG>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qG:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   g6=seq[start-1:start-1+ell]
  kG+=charge
  elements.append((idx,kind,start,ell,d,n7,charge,kG))
  for x in set(g6):
   covering_counts[x]+=1
 payload=kG;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=k7+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":k7,"preamble":k7,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def p9(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jK=False,sB=32,hs="fixed",header_mode=
 "primary",op=8,ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 width_v=max(1,mJ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ht:
   raw.append(("literal",i));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sB):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kG=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hH=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hH;split["control"]+=8;split["literal_payload"]+=hH
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   g6=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,kG+charge))
  else:
   _k,start,d,ell=item
   if ell<=op:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g6=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,kG+charge))
  kG+=charge
  for x in set(g6):
   covering_counts[x]+=1
 payload=kG;decoded=[];ok=True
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
def nF(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jK=False,block=8,hs="fixed",header_mode=
 "primary",match_charge=16,ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 width_v=max(1,mJ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ht:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rV=len(raw)
 blocks=(rV+block-1)//block if rV else 0;full_blocks=rV//block
 partial_items=rV%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kG=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iH=block if idx<=full_blocks*block else partial_items
  lH=8.0/iH if iH else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lH
   allocated[start]+=charge;g6=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lH;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g6=seq[start:start+ell]
  kG+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kG if kG!=int(kG)else int(
   kG)))
  for x in set(g6):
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
def nI(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jK=False,block=8,hs="fixed",header_mode=
 "primary",match_charge=16,ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 width_v=max(1,mJ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ht:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ka(seq,i,window,max_len,overlap,jK)
  hd=ell<min_match
  if lazy and not hd and i+1<n:
   pD,_dn=ka(seq,i+1,window,max_len,overlap,jK)
   if pD>=ell+1:
    hd=True
  if hd:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rV=len(raw)
 blocks=(rV+block-1)//block if rV else 0;full_blocks=rV//block
 partial_items=rV%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kG=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iH=block if idx<=full_blocks*block else partial_items
  lH=8.0/iH if iH else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lH
   allocated[start]+=charge;g6=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lH;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g6=seq[start:start+ell]
  kG+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kG if kG!=int(kG)else int(
   kG)))
  for x in set(g6):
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
def gq(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def ly(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jK=False,block=8,hs="fixed",header_mode=
 "primary",match_charge=16,ht=False,cu=None):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 width_v=max(1,mJ(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if ht:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cu if cu else gq(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=ka(chunk,i,eff_w,cap,overlap,jK);hd=ell<min_match
   if lazy and not hd and i+1<len(chunk):
    lb2=cu if cu else gq(i+1)
    pD,_dn=ka(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jK)
    if pD>=ell+1:
     hd=True
   if hd:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hs=="huffman":
  lit_lengths=bD(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 dY=[0]*len(chunks)
 for item in raw:
  dY[item[0]]+=1
 blocks=sum((c+block-1)//block for c in dY)
 full_blocks=sum(c//block for c in dY)
 partial_blocks=sum(1 for c in dY if c%block)
 partial_items=dY[-1]%block if dY else 0;pp=Counter()
 iI=[];li=[]
 for item in raw:
  ci=item[0];hI=pp[ci];pp[ci]+=1;bi=hI//block
  li.append((ci,bi))
 iG=Counter(li);block_starts=[];jz=set()
 for item,key in zip(raw,li):
  if key not in jz:
   jz.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kG=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 eV=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lH=8.0/iG[li[idx-1]]
  hl=(16.0/dY[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lH+hl;allocated[start]+=charge
   g6=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lH+hl
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g6=seq[start:start+ell]
  eV[ci]+=base;kG+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),kG if kG!=int(kG)else
   int(kG)))
  for x in set(g6):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rp=(dY[ci]+block-1)//block
  eV[ci]+=8*rp+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),dY[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),eV[ci])for ci in range(len(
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
def mt(of,ring,jv):
 if jv and of in ring:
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
 if jv:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qd(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jK=False,jv=True,hs=
 "huffman",header_mode="primary",kT=0,ht=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 pR={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mJ(v))if v>1 else 1
 ko=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(ko):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if ht:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pR[block[i]],None
     ))
    i+=1
    continue
   ell,d=ka(block,i,window,max_len,overlap,jK)
   hd=ell<min_match
   if lazy and not hd and i+1<len(block):
    pD,_dn=ka(block,i+1,window,max_len,overlap,jK)
    if pD>=ell+1:
     hd=True
   if hd:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pR[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mt(d,ring,jv);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 dX=[0]*len(ko)
 for item in raw:
  dX[item[0]]+=1
 hx=[];eR=[];block_headers=[]
 for bi in range(len(ko)):
  items=[r for r in raw if r[0]==bi];nM=Counter(r[9]for r in items)
  pY=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hm(nM);ll,_,_=hm(pY)
  hx.append(ml);eR.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nM)+4*len(pY))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kG=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 eU=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hs=="fixed":
   nL=width_v
  else:
   nL=hx[bi][sym]
  jf=eR[bi][ls]if ls is not None else 0
  kS=extra+(kT if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nL;split["length_tree"]+=jf
  split["extra_offset"]+=kS;iC=nL+jf+kS
  element_bases.append(iC)
  hl=(block_headers[bi]/dX[bi]if dX[
   bi]else 0.0)
  charge=iC+hl
  if kind=="literal":
   allocated[start]+=charge;g6=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   g6=seq[start:start+ell]
  eU[bi]+=iC;kG+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),kG if kG!=int(
   kG)else int(kG)))
  for x in set(g6):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(ko):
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
     if jv:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jv:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),dX[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),eU[bi])for bi in range(len(
  ko)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(ko),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hx),"length_distinct":sum(
  len(x)for x in eR),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bS(sC):
 bits=bin(sC+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kp(seq,block_size=4096,sP=True,sQ=True,sR=True
 ,eX=False,group_size=50,header_mode="primary",i2=
 False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq))
 ko=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sc=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hk=0;kG=0.0;decoded=[];ok=True
 for bi,block in enumerate(ko):
  base=bi*block_size;eI=gy(set(block));sent=jC(block)
  if eX:
   alphabet=[sent]+eI
  else:
   alphabet=eI+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sP:
   ext=block+[sent];order=b1([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   iP=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   iP=[base+j for j in range(len(block))]
  if sQ:
   mtf=lL(last,alphabet)
  else:
   mtf=[]
  sc.extend(mtf)
  dI=([ln for val,ln in sD(mtf)if val==0]if sQ
   else[])
  zero_runs.extend(dI);coded=[]
  if sQ:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sR:
     sC=1
     while j+sC<len(mtf)and mtf[j+sC]==0:
      sC+=1
     cover=tuple(range(j,j+sC))
     for sym in bS(sC):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sC
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;iM=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;iM=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if i2:
   width=max(1,mJ(iM))if iM>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    iM)}
   l6=0
  else:
   lengths=bD(freq,list(range(iM)),20);l6=5
   qB=lengths[0]
   for sym in range(iM):
    l6+=1+2*abs(lengths[sym]-qB);qB=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(iM))
  groups= -(-len(coded)//group_size);hk+=groups;f0=3+15+groups
  ja=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  kC=sum(lengths[sym]for sym,_k,_c in coded)
  qu=(ja+f0+l6);block_headers.append(ja)
  block_overheads.append(qu);split["block_header"]+=ja
  split["selector"]+=f0;split["table_header"]+=l6
  split["coded"]+=kC
  per_block.append((bi,len(block),a_size,primary_index,len(
   dI),len(coded),groups,qu+kC))
  spread=(qu+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qu/len(coded);kG+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),kG if kG!=int(kG)else
    int(kG)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oa=set()
   for j in cover:
    pos=iP[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oa.add(seq[pos])
   for x in oa:
    covering_counts[x]+=1
  if sQ:
   for j,v in enumerate(mtf):
    if v==0 and iP[j]is not None:
     covered_counts[seq[iP[j]]]+=1
  sL=[sym for sym,_k,_c in coded]
  if i2:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sL)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=j1(lengths,list(range(iM)))
   bitstr="".join(codes[sym]for sym in sL)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sL or consumed!=kC:
   ok=False
  if sQ:
   sd=[];sl=[]
   for sym in got:
    if sym==eob:
     break
    if sR and sym in(0,1):
     sl.append(sym)
     continue
    if sl:
     sC=sum((d+1)*(1<<k)for k,d in enumerate(sl))
     sd.extend([0]*sC);sl=[]
    sd.append(0 if sym==0 else sym-1)
   if sl:
    sC=sum((d+1)*(1<<k)for k,d in enumerate(sl))
    sd.extend([0]*sC)
   lst=list(alphabet);pV=[]
   for idx in sd:
    x=lst[idx];pV.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   pV=[alphabet[sym]for sym in got if sym!=eob]
  if sP:
   starts={}
   for pos,x in enumerate(sorted(pV,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in pV:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   mP=[];idx=primary_index
   for _ in range(len(pV)):
    mP.append(pV[idx]);idx=lf[idx]
   sv=mP[::-1];mG=sv[:-1]
   if sv!=ext:
    ok=False
  else:
   mG=pV
  if mG!=block:
   ok=False
  decoded.extend(mG)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(ko),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sc,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hk,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dG(value):
 return 8*(-(-max(1,value.bit_length())//7))
def sZ(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jK=False,qG=4,cX=
 False,cC=True,kx="choice",container_mode=
 "primary",fQ=2):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 wlit=max(1,mJ(v))if v else 0
 kz=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;kG=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kz):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=ka(chunk,i,window,max_len,overlap,jK)
   hd=ell<min_match
   if lazy and not hd and i+1<m:
    pD,_dn=ka(chunk,i+1,window,max_len,overlap,jK)
    if pD>=ell+1:
     hd=True
   if hd:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];l8=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=fQ+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pX=mJ(ell)
    if qG>0 and arg in ring:
     slot=ring.index(arg);charge=4+pX;tkind="rep_match"
    else:
     slot= -1;charge=20+pX;tkind="explicit_match"
    if qG>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qG:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   l8+=charge
  props=8 if(cC or ci==0)else 0;jj=40+props
  hw=l8+32;f8=24;e4=m*wlit
  if kx=="uncompressed":
   choice="uncompressed"
  elif kx=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jj+hw<=f8+
    e4 else"uncompressed")
  if cX or ci==0:
   reset="dict+state+props"
  elif cC:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   ja=jj;hH=hw
  else:
   ja=f8;hH=e4;reset="uncompressed"
  chunk_headers+=ja;chunk_payloads+=hH
  sF=(f8+e4-ja-hH)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   ja,hH,sF))
  counts[choice+"_chunk"]+=1;spread=ja/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kL=32/m
   for t in range(m):
    allocated[base+t]+=kL
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;kG+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kG))
    element_bases.append(charge);g6=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(g6):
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
   kG+=hH
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hH,kG))
   element_bases.append(hH)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kt=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kt)//8
  )
 varints=(dG(1),dG(unpadded),dG(n)
  )
 nq=8+sum(varints);le=nq+(-nq)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kt,"index":le,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kz),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eb=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dh=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dg=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cE=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cL(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(eb)-1):
  if eb[idx]<=ml<eb[idx+1]:
   return(257+idx,eb[idx],dh[idx])
 return 285,258,0
def b6(of):
 of=min(max(of,1),32768)
 for idx in range(len(dg)-1):
  if dg[idx]<=of<dg[idx+1]:
   return(idx,dg[idx],cE[idx])
 return(29,dg[29],cE[29])
def mr(lengths):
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
def nj(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jK=False,kn="dynamic",container_mode="primary",
 jl=None,cv=0):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 wlit=max(1,mJ(v))if v else 0
 if jl:
  chunks=[seq[i:i+jl]for i in range(0,n,jl)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kG=0;decoded=[];ok=True;pI=tuple(0 for _ in range(286))
 kY=tuple(0 for _ in range(30));pH=tuple(0 for _ in range(19))
 ne=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jl if jl else 0);m=len(chunk)
  eK=gy(set(chunk))
  sym_of={x:i for i,x in enumerate(eK)};raw=[]
  if kn=="stored":
   raw=[]
  elif kn=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ka(chunk,i,window,max_len,overlap,jK);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pD,_dn=ka(chunk,i+1,window,max_len,overlap,jK
      )
     if pD>=ell+1:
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
    ll_freq[cL(ell)[0]]+=1;dist_freq[b6(arg)[0]]+=1
  if kn!="stored":
   ll_freq[256]+=1
  if kn in("dynamic","static"):
   hu=bD(ll_freq,list(range(286)),15)
   eM=bD(dist_freq,list(range(30)),15)
  elif kn=="fixed":
   hu={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eM={x:5 for x in range(30)}
  else:
   hu={x:0 for x in range(286)};eM={x:0 for x in range(30)}
  r0=[hu[x]for x in range(286)]
  mW=[eM[x]for x in range(30)]
  if kn in("dynamic","static"):
   rle=mr(r0+mW);ru=Counter(sym for sym,_t,_e in rle)
   g0=bD(ru,list(range(19)),7)
   table=sum(g0[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kn=="fixed":
   rle=[];g0={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g0={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pI=tuple(r0);kY=tuple(mW)
   pH=tuple(g0[x]for x in range(19));ne=list(rle)
  l8=0;lK=0;hy=0
  if kn=="stored":
   l8=m*wlit;kG+=l8
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,l8,
    kG))
   element_bases.append(l8)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hu[sym_of[arg]];lK+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cL(ell);dsym,_db,dextra=b6(arg)
     charge=(hu[lsym]+lextra+eM[dsym]+dextra);hy+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     g6=chunk[start:start+ell]
     for x in set(g6):
      covering_counts[x]+=1
     for x in g6:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    l8+=charge;kG+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kG))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pF=(0 if kn=="stored"else hu[256])
  if kn!="stored":
   kG+=pF
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pF,
    kG))
   element_bases.append(pF);counts["eob"]+=1
  if kn=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+l8+pF))%8
  gzip_header=80+cv;trailer=64;f4=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   f4=0
  hz=(gzip_header+block_header+f4+l8+
   pF+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=f4;split["tokens"]+=l8;split["eob"]+=pF
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lK+hy,lK,hy
   ,gzip_header,block_header,f4,l8,pF,padding,
   trailer,hz))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pI
  ,"dist_lengths":kY,"cl_lengths":pH,"rle":ne,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oF(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jK=False,kn="dynamic",container_mode="primary",
 jl=None,cv=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 wlit=max(1,mJ(v))if v else 0
 if jl:
  chunks=[seq[i:i+jl]for i in range(0,n,jl)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kG=0;decoded=[];ok=True;pI=tuple(0 for _ in range(286))
 kY=tuple(0 for _ in range(30));pH=tuple(0 for _ in range(19))
 ne=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jl if jl else 0);m=len(chunk)
  eK=gy(set(chunk))
  sym_of={x:i for i,x in enumerate(eK)};raw=[]
  if kn=="stored":
   raw=[]
  elif kn=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ka(chunk,i,window,max_len,overlap,jK);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pD,_dn=ka(chunk,i+1,window,max_len,overlap,jK
      )
     if pD>=ell+1:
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
    ll_freq[cL(ell)[0]]+=1;dist_freq[b6(arg)[0]]+=1
  if kn!="stored":
   ll_freq[256]+=1
  if kn in("dynamic","static"):
   hu=bD(ll_freq,list(range(286)),15)
   eM=bD(dist_freq,list(range(30)),15)
  elif kn=="fixed":
   hu={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eM={x:5 for x in range(30)}
  else:
   hu={x:0 for x in range(286)};eM={x:0 for x in range(30)}
  r0=[hu[x]for x in range(286)]
  mW=[eM[x]for x in range(30)]
  if kn in("dynamic","static"):
   rle=mr(r0+mW);ru=Counter(sym for sym,_t,_e in rle)
   g0=bD(ru,list(range(19)),7)
   table=sum(g0[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kn=="fixed":
   rle=[];g0={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g0={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pI=tuple(r0);kY=tuple(mW)
   pH=tuple(g0[x]for x in range(19));ne=list(rle)
  l8=0;lK=0;hy=0
  if kn=="stored":
   l8=m*wlit;kG+=l8
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,l8,
    kG))
   element_bases.append(l8)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hu[sym_of[arg]];lK+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cL(ell);dsym,_db,dextra=b6(arg)
     charge=(hu[lsym]+lextra+eM[dsym]+dextra);hy+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     g6=chunk[start:start+ell]
     for x in set(g6):
      covering_counts[x]+=1
     for x in g6:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    l8+=charge;kG+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kG))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pF=(0 if kn=="stored"else hu[256])
  if kn!="stored":
   kG+=pF
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pF,
    kG))
   element_bases.append(pF);counts["eob"]+=1
  if kn=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+l8+pF))%8
  zlib_header=16+cv;trailer=32;f4=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   f4=0
  hz=(zlib_header+block_header+f4+l8+
   pF+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=f4;split["tokens"]+=l8;split["eob"]+=pF
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lK+hy,lK,hy
   ,zlib_header,block_header,f4,l8,pF,padding,
   trailer,hz))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pI
  ,"dist_lengths":kY,"cl_lengths":pH,"rle":ne,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rc(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jK=False,kn="dynamic",container_mode="primary",
 jl=None,cv=0):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 wlit=max(1,mJ(v))if v else 0
 if jl:
  chunks=[seq[i:i+jl]for i in range(0,n,jl)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 kG=0;decoded=[];ok=True;pI=tuple(0 for _ in range(286))
 kY=tuple(0 for _ in range(30));pH=tuple(0 for _ in range(19))
 ne=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jl if jl else 0);m=len(chunk)
  eK=gy(set(chunk))
  sym_of={x:i for i,x in enumerate(eK)};raw=[]
  if kn=="stored":
   raw=[]
  elif kn=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ka(chunk,i,window,max_len,overlap,jK);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pD,_dn=ka(chunk,i+1,window,max_len,overlap,jK
      )
     if pD>=ell+1:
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
    ll_freq[cL(ell)[0]]+=1;dist_freq[b6(arg)[0]]+=1
  if kn!="stored":
   ll_freq[256]+=1
  if kn in("dynamic","static"):
   hu=bD(ll_freq,list(range(286)),15)
   eM=bD(dist_freq,list(range(30)),15)
  elif kn=="fixed":
   hu={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eM={x:5 for x in range(30)}
  else:
   hu={x:0 for x in range(286)};eM={x:0 for x in range(30)}
  r0=[hu[x]for x in range(286)]
  mW=[eM[x]for x in range(30)]
  if kn in("dynamic","static"):
   rle=mr(r0+mW);ru=Counter(sym for sym,_t,_e in rle)
   g0=bD(ru,list(range(19)),7)
   table=sum(g0[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kn=="fixed":
   rle=[];g0={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g0={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pI=tuple(r0);kY=tuple(mW)
   pH=tuple(g0[x]for x in range(19));ne=list(rle)
  l8=0;lK=0;hy=0
  if kn=="stored":
   l8=m*wlit;kG+=l8
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,l8,
    kG))
   element_bases.append(l8)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hu[sym_of[arg]];lK+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cL(ell);dsym,_db,dextra=b6(arg)
     charge=(hu[lsym]+lextra+eM[dsym]+dextra);hy+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     g6=chunk[start:start+ell]
     for x in set(g6):
      covering_counts[x]+=1
     for x in g6:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    l8+=charge;kG+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kG))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pF=(0 if kn=="stored"else hu[256])
  if kn!="stored":
   kG+=pF
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pF,
    kG))
   element_bases.append(pF);counts["eob"]+=1
  if kn=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+l8+pF))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cv if mi==0 else 0;f4=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   f4=0
  hz=(local_header+central_directory+eocd+extra+block_header+
   f4+l8+pF+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=f4;split["tokens"]+=l8;split["eob"]+=pF
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lK+hy,lK,hy
   ,local_header,block_header,f4,l8,pF,padding,
   central_directory,eocd,extra,hz))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pI
  ,"dist_lengths":kY,"cl_lengths":pH,"rle":ne,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if kn=="stored"else 8)}
h7=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def il(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(h7,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fq(header):
 return sum(header)
def q0(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kP=None):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if kP:
  chunks=[seq[i:i+kP]for i in range(0,n,kP)]or[[]]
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
 fD=0;iW=0
 if fmt in("pax","longname"):
  fD=1;iW=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 dL=0;fw=0;eJ=0;ja=0;dM=0
 kG=0;decoded=[];ok=True;hg=None;kZ=0;qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   qX=m*wlit;data_bytes=dict_bytes+(qX+7)//8;data_bits=qX
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  gX=((data_bytes+511)//512)*512 if data_bytes else 0
  mH=gX-data_bytes
  hdr=il(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hg=hdr;kZ=data_bytes
  ja+=4096;dM+=8*gX;dL+=data_bits
  fw+=byte_pad;eJ+=mH;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=gX//512
  nY.append((ei,m,fmt,data_mode,m,4096,8*gX,8*mH+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   kG+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 pE=8*512*end_blocks
 subtotal_bytes=512*fD+(512 if fD else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in nY)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jr=8*record_bytes;kS=8*iW;m9=len(chunks)
 split={"header_name":800*m9,"header_rest":3296*m9,
  "extra_entry":kS,"data_bits":dL,"dictionary":8*
  dict_bytes*m9 if data_mode=="dictionary"else 0,"byte_padding":
  fw,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in nY)),"end_blocks":pE,"record_padding":
  jr}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dL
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
 checksum=fq(hg)if hg else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":m9,
  "chunk_size":kP or 0,"window":blocking,"per_chunk":tuple(
  nY),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dM,"packed_bytes":
  dM//8,"metadata":{"bytes":total_bytes,"pack":m9,
  "unpack":end_blocks,"files":m9+fD,"name_bytes":len(
  name)},"lit_bits":dL,"rep_bits":fw,"exp_bits":
  split["block_padding"],"uncomp_bits":jr,"files":m9+
  fD,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":kZ,
  "data_blocks_bytes":((kZ+511)//512)*512 if kZ else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gf=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gj(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mp(fmt,k9,qj):
 total=k9+qj+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eu(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def mS(seq,fmt="newc",trailer=True,archive_block=512,nR=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kP=None):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if kP:
  chunks=[seq[i:i+kP]for i in range(0,n,kP)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  name=b"x"
 elif nR=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 dL=0;fw=0;kG=0;decoded=[];ok=True;qz=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 k0=();kZ=0;i0=0;eO=0;subtotal_bytes=0
 def iW(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def mz(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=iW(kind)
  hdr,_vals=gj(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mp(fmt,len(hdr),len(ename));dpad=eu(fmt,len(edata))
  sN=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sN
  subtotal_bytes+=sN;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  mz(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  hdr,vals=gj(name,data_bytes,fmt=fmt,check=check)
  npad=mp(fmt,len(hdr),len(name));dpad=eu(fmt,data_bytes)
  if ei==0:
   k0=vals;kZ=data_bytes;i0=check;eO=dpad
  r5=6 if fmt!="binary"else 2;split["header_magic"]+=8*r5
  split["header_fields"]+=8*(len(hdr)-r5);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  iS=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=iS
  dL+=data_bits;fw+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nY.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 if extra_entry=="hardlink":
  mz("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gj(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mp(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  ip=(-subtotal_bytes)%archive_block
 else:
  ip=0
 split["archive_padding"]=8*ip;total=sum(split.values())
 hH=dL
 if container_mode=="data_only":
  total=hH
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
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);m9=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  m9,"chunk_size":kP or 0,"window":archive_block,
  "per_chunk":tuple(nY),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(kZ+eO),
  "packed_bytes":kZ+eO,"metadata":{"bytes":
  total_bytes,"pack":m9,"unpack":1 if trailer else 0,"files":
  m9+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dL,"rep_bits":fw,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  m9+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":i0,"check_hex":"%08x"%i0,
  "data_bytes":kZ,"data_padded_bytes":kZ+eO,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":ip,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":k0,
  "header_hex":tuple("%08x"%x for x in k0),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":nY[0][5]//8 if nY else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jP=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mn=b"!<arch>\n";d7=b"!<thin>\n"
def jZ(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gh(data_bytes):
 return data_bytes%2
def rn(seq,fmt="primary",nR="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kP=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if kP:
  chunks=[seq[i:i+kP]for i in range(0,n,kP)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="x/"
 elif nR=="no_slash":
  member_name="identifiers"
 elif nR=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 dL=0;fw=0;kG=0;decoded=[];ok=True;qz=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 k0=();fH=();kZ=0;eO=0;kU=()
 fE=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mA(jJ):
  nonlocal kU,fE
  hdr,vals,renders=jZ("//",len(jJ),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gh(len(jJ));sN=60+len(jJ)+dpad
  split["extra_member"]+=8*sN;counts["extra_member"]+=1;kU=vals
  fE=renders
 if fmt=="gnu"or nR=="long":
  mA((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=jZ("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;kU=vals
  fE=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
   name_field="#1/11";l3=data_bytes+11;split["extra_member"]+=88
   dpad=gh(l3)
  elif fmt=="gnu"or nR=="long":
   name_field="/0";l3=data_bytes;dpad=gh(data_bytes)
  else:
   name_field=member_name;l3=data_bytes;dpad=gh(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=jZ(name_field,l3,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   k0=vals;fH=renders;kZ=data_bytes;eO=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dL+=data_bits
  fw+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  nY.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 total=sum(split.values());hH=0 if fmt=="thin"else dL
 if container_mode=="data_only":
  total=hH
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
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);m9=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  m9,"chunk_size":kP or 0,"window":68,"per_chunk":tuple(
  nY),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else kZ)+
  eO),"packed_bytes":(0 if fmt=="thin"else kZ)+
  eO,"metadata":{"bytes":total_bytes,"pack":m9,
  "unpack":extra_n,"files":m9+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dL,"rep_bits":fw,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":m9+
  extra_n,"extra_n":extra_n,"archive_blocks":m9+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":kZ,"check_hex":str(
  kZ).ljust(10),"data_bytes":kZ,"data_padded_bytes":
  kZ+eO,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":eO,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":k0,
  "header_hex":fH,"trailer_vals":kU,"trailer_hex":
  fE,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
ef=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
di=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mw(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gx(value):
 return len(mw(value))
def ke(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kd(fields):
 size=len(fields);body=mw(size)+fields;crc=ke(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dA(solid=False):
 fields=(mw(1)+mw(0)+mw(1 if solid else 0))
 return kd(fields)
def eA():
 fields=(mw(5)+mw(0)+mw(0))
 return kd(fields)
def dz(name,data_bytes,q5=None):
 if q5 is None:
  q5=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,q5,32,0,2,len(name_b))
 fields=b"".join(mw(x)for x in vals)+name_b;block,crc,size=kd(fields)
 renders=tuple(tuple(mw(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gx(size)),("type",1),(
  "header_flags",1),("data_size",gx(data_bytes)),("file_flags",
  1),("unpacked_size",gx(q5)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gx(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qD(seq,rar4=False,solid=False,extra_block=None,nR=
 "primary",container_mode="primary",data_mode="wlit",kP=None,
 f3=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if kP or f3:
  size=kP or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="x"
 elif nR=="long":
  member_name="a"*101
 elif nR=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 dL=0;fw=0;kG=0;decoded=[];ok=True;qz=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 iY={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*iY[extra_block];counts["extra_member"]+=1
 first={};sW=len(chunks)if f3 else 1;oe=7 if rar4 else 8
 lE=13 if rar4 else 8;split["signature"]+=8*oe*sW
 split["main_header"]+=8*lE*sW;split["end_header"]+=64*sW
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  directory=nR=="directory";stored=0 if directory else data_bytes
  q5=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dz(member_name,stored,
   q5)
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
  dL+=data_bits;fw+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nY.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 total=sum(split.values())
 hH=0 if nR=="directory"else dL
 if container_mode=="data_only":
  total=hH
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  mZ=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in mZ)
  for k in mZ:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);m9=len(chunks);total_bytes=total//8
 main_block,main_crc,lG=dA(solid)
 m7,rJ,m8=eA()
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  m9,"chunk_size":(kP or 4096)if(kP or
  f3)else 0,"window":51,"per_chunk":tuple(nY),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":m9,"unpack":extra_n,
  "files":m9+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dL,"rep_bits":fw,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":m9+extra_n,"extra_n"
  :extra_n,"archive_blocks":m9+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mw(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+m9+extra_n+(2*(sW-1)if f3 else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,lG,rJ,m8),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,m8,rJ),
  "trailer_hex":tuple(tuple(mw(x))for x in(5,0,0)),"magic":
  di if rar4 else ef,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
d8=tuple(b"MSCF")
def oY(value):
 return int(value).to_bytes(2,"little")
def oZ(value):
 return int(value).to_bytes(4,"little")
def pk(seq,f7=0,reserved_area=False,n0=False,
 set_id=0,np=0,nR="primary",container_mode="primary",
 data_mode="wlit",kP=None,i3=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP or i3
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="x"
 elif nR=="long":
  member_name="a"*101
 elif nR=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=nR=="directory";files=len(chunks)
 folders=files if i3 else 1
 iW=12 if reserved_area else 24 if n0 else 0
 extra_n=1 if reserved_area else 2 if n0 else 0
 flags=0x0004 if reserved_area else 0x0003 if n0 else 0
 coff_files=36+iW+8*folders;gZ=16+len(member_name)+1
 data_start=coff_files+gZ*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nY=[];ky=[];dL=0
 fw=0;kG=0;decoded=[];ok=True;qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dL+=data_bits;fw+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nY.append((ei,m,"cab",data_mode,m,8*gZ,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 total_blocks=sum(r["blocks"]for r in ky)
 hS=sum(r["stored"]for r in ky)
 total_bytes=data_start+hS+8*total_blocks;folder_starts=[]
 cursor=data_start
 if i3:
  for row in ky:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bM=[r["blocks"]for r in ky]if i3 else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if n0 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dL,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fw}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hH=0 if directory else dL
 if container_mode=="data_only":
  total=hH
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
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0]
 i1=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,np,folder_starts[0],total_blocks,f7,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(oZ(total_bytes)),tuple(oZ(
  coff_files)),tuple(oZ(folder_starts[0])),tuple(oY(
  total_blocks)),tuple(oY(f7)),tuple(oZ(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(nY)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oZ(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hS,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,i1,i1,first["blocks"]),
  "trailer_hex":(tuple(oZ(0)),tuple(oY(i1)),tuple(
  oY(i1))),"magic":d8,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":gZ,
  "trailer_padded":8,"member_name":member_name,"end_magic":(f7
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bM),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rh=(0x60,0xEA)
def oW(value):
 return int(value).to_bytes(2,"little")
def oX(value):
 return int(value).to_bytes(4,"little")
def oV(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pb(seq,method=0,nf=None,extended=False,dH=0
 ,file_comment=0,nR="primary",container_mode="primary",data_mode=
 "wlit",kP=None):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="x"
 elif nR=="long":
  member_name="a"*101
 elif nR=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gK="identifiers.arj";directory=nR=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lF={"volume":0x04,"chapter":0x08}.get(nf,0)
 file_flags=0x01 if nf=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if dH else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gK)+1+dH+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nY=[];ky=[];dL=0
 fw=0;kG=0;decoded=[];ok=True;qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dL+=data_bits;fw+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nY.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 hS=sum(r["stored"]for r in ky)
 total_bytes=main_block+files*file_block+hS+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gK),"main_name_nul":8
  ,"main_comment":8*dH,"main_comment_nul":8,"main_crc":32,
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
  directory else dL,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fw,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hH=0 if directory else dL
 if container_mode=="data_only":
  total=hH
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
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0];archive_blocks=files+2
 lD=(oW(0xEA60)+oW(30)+bytes([30,11,1,2,lF,0,
  2,0])+oX(0)+oX(0)+oX(total_bytes)+oX(0)+
  oW(0)+oW(0)+bytes([0,0]))
 assert len(lD)==34
 main_crc=oV(lD+gK.encode()+b"\x00"+b"c"*
  dH+b"\x00")
 kW=(oW(0xEA60)+oW(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+oX(0)+oX(first["stored"])+
  oX(first["stored"])+oX(oV(first["payload"]))+oW
  (0)+oW(0x20)+oW(0))
 assert len(kW)==34
 file_crc=oV(kW+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lF,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  oV(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lD),tuple(gK.encode()),(0,),tuple(
  oX(main_crc)),tuple(kW),tuple(member_name.encode()),(0,),
  tuple(oX(file_crc)),tuple(oW(0xEA60)+oW(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(nY),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oX(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hS,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lF,file_flags),"trailer_hex":(
  tuple(oW(0xEA60)),tuple(oW(0)),tuple(oX(main_crc))),
  "magic":rh,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lF,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
h6="-lh0-"
def o3(value):
 return int(value).to_bytes(2,"little")
def o4(value):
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
def fh(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def pZ(seq,method="-lh0-",level=1,fC=None,nR=
 "primary",container_mode="primary",data_mode="wlit",kP=None):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="x"
 elif nR=="long":
  member_name="a"*101
 elif nR=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=nR=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fh(fC)
 extra_n=1 if fC else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cx=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 ky=[];dL=0;fw=0;kG=0;decoded=[];ok=True
 qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dL+=data_bits;fw+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nY.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 hS=sum(r["stored"]for r in ky)
 total_bytes=files*header_block+hS+1;rR=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rR*files,"os_id":8*rR*files,"extended_size":16*rR*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dL,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fw,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hH=0 if directory else dL
 if container_mode=="data_only":
  total=hH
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
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0];archive_blocks=files+1
 crc16=j9(first["payload"])
 body=(method.encode()+o4(first["stored"])+o4(first["stored"]
  )+o4(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(o3(crc16)+b"U"+o3(len(extended_data)))
 assert len(body)==cx;checksum=sum(body)%256
 l3=(o3(cx)if level==2 else bytes([
  cx]))
 header_bytes=(l3+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cx,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(l3),(checksum,),tuple(method.encode()),tuple(
  o4(first["stored"])),tuple(member_name.encode()),tuple(o3(
  crc16)),(0x55,)if level else(),tuple(o3(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(nY),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hS,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  o3(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
h0=2;hZ=0x1A
def oT(value):
 return int(value).to_bytes(2,"little")
def oU(value):
 return int(value).to_bytes(4,"little")
def j0(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pa(seq,method=2,nR="primary",container_mode="primary",
 data_mode="wlit",kP=None):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="x"
 elif nR=="long13":
  member_name="a"*13
 elif nR=="truncated":
  member_name=("a"*101)[:13]
 elif nR=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kV=member_name[:13];sh=13-len(kV)
 directory=nR=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nY=[];ky=[];dL=0
 fw=0;kG=0;decoded=[];ok=True;qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dL+=data_bits;fw+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nY.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 hS=sum(r["stored"]for r in ky)
 total_bytes=files*header_block+hS+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kV)*
  files,"nul_padding":8*sh*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dL,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fw,
  "end_marker":16}
 total=sum(split.values());hH=0 if directory else dL
 if container_mode=="data_only":
  total=hH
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
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0];archive_blocks=files+1
 crc16=j0(first["payload"]);field=kV.encode()+bytes(sh)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+oU(first["stored"])+
  oT(0x0021)+oT(0)+oT(crc16)+oU(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kV,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kV),sh,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(oU(first["stored"
  ])),tuple(oT(0x0021)),tuple(oT(crc16)),tuple(oU(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(nY),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hS,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sh,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(oT(crc16))),"magic":(
  0x1A,method),"namesize":len(kV),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kV),sh),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
h8=0;oQ=0xFDC4A7DC
def o7(value):
 return int(value).to_bytes(2,"little")
def o8(value):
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
def ki(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rf(seq,method=0,nR="primary",container_mode="primary",
 data_mode="wlit",kP=None,dH=0,fA=0,
 sV=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="x"
 elif nR=="long13":
  member_name="a"*13
 elif nR=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kV=member_name[:13];sh=13-len(kV);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if dH else 0)+(1 if fA else 0)+(1 if
  sV else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nY=[];ky=[];dL=0
 fw=0;kG=0;decoded=[];ok=True;qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dL+=data_bits;fw+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nY.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 hS=sum(r["stored"]for r in ky)
 iW=dH+files*(fA+sV)
 total_bytes=archive_block_bytes+dH+files*header_block+iW\
  -dH+hS
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kV)*files,
  "nul_padding":8*sh*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  iW,"data_bits":0 if directory else dL,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fw}
 total=sum(split.values());hH=0 if directory else dL
 gJ=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 kO=tuple(k for k in split if k not in gJ and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hH
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gJ)
  for k in gJ:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in kO)
  for k in kO:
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
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0];archive_blocks=files+1
 crc16=kh(first["payload"]);field=kV.encode()+bytes(sh)
 assert len(field)==13;first_offset=archive_block_bytes+dH;offsets=[]
 pos=first_offset
 for r in ky:
  offsets.append(pos);pos+=header_block+sV+fA+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kh(first["payload"])
 crc32=ki(first["payload"])
 bJ=archive_block_bytes if dH else 0
 cr=(offsets[0]+header_block+sV if fA else
  0)
 next_offset=offsets[1]if files>1 else 0
 fv=(o8(oQ)+o8(first_offset)+o8(0)+
  bytes([2,10])+o8(bJ)+o7(dH)+
  bytes(12)+bytes(2))
 assert len(fv)==34
 iS=(o8(oQ)+o8(next_offset)+o8(offsets[0
  ])+o7(0x0021)+o7(0)+o7(crc16)+o8(first["stored"
  ])+o8(first["stored"])+bytes([2,10,deleted,0])+o8(
  cr)+o7(fA)+field+bytes([sV,0])+
  o8(crc32)+bytes(1))
 assert len(iS)==header_block;header_bytes=fv+iS
 checksum=crc16
 header_vals=(oQ,first_offset,0,2,10,bJ,
  dH,12,oQ,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cr,
  fA,kV,sV,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kV),sh,13,method)
 header_hex=(tuple(o8(oQ)),tuple(o8(first_offset)),
  tuple(o8(0)),(2,),(10,),tuple(o8(bJ)),
  tuple(o7(dH)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (o8(oQ)),tuple(o8(next_offset)),tuple(o8(
  offsets[0])),tuple(o7(0x0021)),tuple(o7(0)),tuple(o7(
  crc16)),tuple(o8(first["stored"])),tuple(o8(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(o8(cr)),tuple(
  o7(fA)),tuple(field),(sV,),(0,),tuple(o8(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(nY),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hS,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sh,files)
  ,"trailer_hex":((0,),tuple(field),tuple(o7(crc16))),"magic":(
  oQ,),"namesize":len(kV),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kV),sh),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jU=b"PACK"
def o5(value):
 return int(value).to_bytes(4,"little")
def qx(seq,nR="primary",container_mode="primary",data_mode=
 "wlit",kP=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="x"
 elif nR=="long56":
  member_name="a"*56
 elif nR=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kV=member_name[:56];sh=56-len(kV);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 ky=[];dL=0;fw=0;kG=0;decoded=[];ok=True
 qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dL+=data_bits;fw+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nY.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 hS=sum(r["stored"]for r in ky);iW=0
 total_bytes=archive_block_bytes+hS+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kV)*files,"nul_padding":8*sh*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dL,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fw}
 total=sum(split.values());hH=dL
 gJ=("magic","directory_offset","directory_length")
 kO=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hH
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gJ)
  for k in gJ:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kO)
  for k in kO:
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
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0];archive_blocks=files+1
 field=kV.encode()+bytes(sh);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in ky:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in ky:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fv=(jU+o5(dir_offset)+o5(dir_length))
 assert len(fv)==12
 iS=(field+o5(offsets[0])+o5(first["stored"]))
 assert len(iS)==header_block;header_bytes=fv+iS
 header_vals=("PACK",dir_offset,dir_length,kV,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kV),sh,56,0,layout,data_mode)
 header_hex=(tuple(jU),tuple(o5(dir_offset)),tuple(o5
  (dir_length)),tuple(field),tuple(o5(offsets[0])),tuple(o5(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(nY),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hS,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sh,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kV),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kV),sh),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
jW=b"PWAD"
def o6(value):
 return int(value).to_bytes(4,"little")
def q7(seq,nR="primary",lC="primary",container_mode=
 "primary",data_mode="wlit",kP=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="X"
 elif nR=="lower":
  member_name="identifi"
 elif nR=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kV=member_name[:8];sh=8-len(kV)
 magic=b"IWAD"if lC=="iwad"else jW;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 ky=[];dL=0;fw=0;kG=0;decoded=[];ok=True
 qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dL+=data_bits;fw+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nY.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 hS=sum(r["stored"]for r in ky);iW=0
 total_bytes=archive_block_bytes+hS+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kV)*files,"nul_padding":8*
  sh*files,"extra_entry":0,"data_bits":dL,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fw}
 total=sum(split.values());hH=dL
 gJ=("magic","numlumps","infotableofs")
 kO=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hH
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gJ)
  for k in gJ:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kO)
  for k in kO:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0];archive_blocks=files+1
 field=kV.encode()+bytes(sh);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in ky:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in ky:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fv=(magic+o6(files)+o6(dir_offset))
 assert len(fv)==12
 iS=(o6(offsets[0])+o6(first["stored"])+field)
 assert len(iS)==header_block;header_bytes=fv+iS
 header_vals=(magic.decode(),files,dir_offset,kV,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kV),sh,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(o6(files)),tuple(o6(
  dir_offset)),tuple(o6(offsets[0])),tuple(o6(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(nY),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hS,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sh,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kV),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kV),sh),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ea=b"KenSilverman"
def o0(value):
 return int(value).to_bytes(4,"little")
def pM(seq,nR="primary",qU="primary",container_mode=
 "primary",data_mode="wlit",kP=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="X.DAT"
 elif nR=="lower":
  member_name="identifi.dat"
 elif nR=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kV=member_name[:12];sh=12-len(kV)
 signature=b"kensilverman"if qU=="lower_sig"else ea;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 ky=[];dL=0;fw=0;kG=0;decoded=[];ok=True
 qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dL+=data_bits;fw+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nY.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 hS=sum(r["stored"]for r in ky);iW=0
 total_bytes=archive_block_bytes+hS+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kV)*files
  ,"nul_padding":8*sh*files,"size":32*files,"extra_entry":0,
  "data_bits":dL,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fw}
 total=sum(split.values());hH=dL
 gJ=("signature","numfiles");kO=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hH
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gJ)
  for k in gJ:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kO)
  for k in kO:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0];archive_blocks=files+1
 field=kV.encode()+bytes(sh);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in ky:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in ky:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fv=(signature+o0(files));assert len(fv)==16
 iS=(field+o0(first["stored"]));assert len(iS)==header_block
 header_bytes=fv+iS
 header_vals=(signature.decode(),files,dir_offset,kV,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kV),sh,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(o0(files)),tuple(o0(
  dir_offset)),tuple(field),tuple(o0(first["stored"])),tuple(
  o0(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(nY),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hS,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sh,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kV),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kV),sh),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ec=b"DHF"
def o1(value):
 return int(value).to_bytes(4,"little")
def pP(seq,nR="primary",qU="primary",container_mode=
 "primary",data_mode="wlit",kP=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 size=kP
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nR=="short":
  member_name="X.DAT"
 elif nR=="lower":
  member_name="identifiers.d"
 elif nR=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kV=member_name[:13];sh=13-len(kV)
 signature=b"dhf"if qU=="lower_sig"else ec;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nY=[]
 ky=[];dL=0;fw=0;kG=0;decoded=[];ok=True
 qz=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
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
  ky.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dL+=data_bits;fw+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nY.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
   elements.append((len(elements)+1,ei,"literal",qz+t+1,1,(x,index[
    x]),charge,kG))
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
  qz+=m
 hS=sum(r["stored"]for r in ky);iW=0
 total_bytes=archive_block_bytes+hS+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kV)*files
  ,"nul_padding":8*sh*files,"size":32*files,"extra_entry":0,
  "data_bits":dL,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fw}
 total=sum(split.values());hH=dL
 gJ=("signature","numfiles");kO=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hH
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gJ)
  for k in gJ:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kO)
  for k in kO:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hH
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ky[0];archive_blocks=files+1
 field=kV.encode()+bytes(sh);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in ky:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in ky:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fv=(signature+o1(files));assert len(fv)==7
 iS=(field+o1(first["stored"]));assert len(iS)==header_block
 header_bytes=fv+iS
 header_vals=(signature.decode(),files,dir_offset,kV,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kV),sh,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(o1(files)),tuple(o1(
  dir_offset)),tuple(field),tuple(o1(first["stored"])),tuple(
  o1(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hH,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(nY),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hS,"packed_bytes":hS,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dL,"rep_bits":
  fw,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hS,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sh,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kV),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kV),sh),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
h5=b"(This file must be converted with BinHex 4.0)"
e8=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(e8)==64;assert len(h5)==45
def j5(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dq(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def go(data):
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
def j6(data,qP):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qP and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pQ(seq,ir="primary",line_mode="lf",wrap=64,nR=
 "primary",os="primary",fZ="empty",qO="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if nR=="short":
  member_name="X.DAT"
 elif nR=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oq="BINA"if os=="bina_muse"else"TEXT"
 ry="MUSE"if os=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qI=payload if fZ=="copy"else b"";name_bytes=member_name.encode()
 la=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oq.
  encode()+ry.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qI).to_bytes(4,"big"))
 k6=j5(la);pw=j5(payload)
 hL=j5(qI);header=la+k6.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pw.to_bytes(2,"big")+qI+hL.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=la+payload+qI
 else:
  binary=(header+payload+pw.to_bytes(2,"big")+qI+hL
   .to_bytes(2,"big"))
 gU=len(binary)
 if qO=="run":
  rle,escaped=go(binary)
 else:
  rle,escaped=dq(binary)
 n9=len(rle);encoded_chars=(8*n9+5)//6
 qw=encoded_chars*6-8*n9
 acc=int.from_bytes(rle,"big")<<qw if n9 else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(e8[(acc>>shift)&63])
 rI="".join(chars).encode();assert len(rI)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rI[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lm=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=h5
 if ir in("no_banner","banner_excluded"):
  it=b"";iq=0;eH=0
 elif ir=="banner_no_lf":
  it=banner;iq=8*len(banner);eH=0
 else:
  it=banner+eol;iq=8*len(banner);eH=8*len(eol)
 if ir=="colons_lfs_excluded":
  text=banner+rI
  split={"banner":iq,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(it+b":"+body+b":"+eol)
  split={"banner":iq,"banner_lf":eH,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lm,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if ir not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if ir=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif ir=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if ir!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rI:
   ok=False
  rev={c:i for i,c in enumerate(e8)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qw and value&((1<<qw)-1):
   ok=False
  qN=(value>>qw).to_bytes(n9,"big")if n9 else b""
  if qN!=rle:
   ok=False
  iD=j6(qN,qO=="run")
  if iD!=binary:
   ok=False
  if container_mode=="no_header":
   fork=iD[:data_bytes]if iD else b""
   rest=iD[data_bytes:]if iD else b""
   if len(rest)!=4+len(qI):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pw:
    ok=False
   elif rest[2:2+len(qI)]!=qI:
    ok=False
   elif int.from_bytes(rest[2+len(qI):],"big")!=hL:
    ok=False
  elif container_mode=="no_crcs":
   fork=iD[len(la):len(la)+data_bytes]if iD else b""
   if iD[:len(la)]!=la:
    ok=False
  else:
   if iD[:len(header)]!=header:
    ok=False
   fork=iD[len(header):len(header)+data_bytes]if iD else b""
   tail=iD[len(header)+data_bytes:]if iD else b""
   if len(tail)!=4+len(qI):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pw:
    ok=False
   elif tail[2:2+len(qI)]!=qI:
    ok=False
   elif int.from_bytes(tail[2+len(qI):],"big")!=hL:
    ok=False
   if j5(la)!=k6:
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
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(h5.decode(),member_name,0,oq,ry,0,
  data_bytes,len(qI),k6,pw,hL,gU,
  n9,escaped,encoded_chars,lm,qw,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oq.encode()),tuple(ry.
  encode()),tuple(k6.to_bytes(2,"big")),tuple(pw.to_bytes(2
  ,"big")),tuple(hL.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qI)),("encoded_chars",encoded_chars),("lines"
  ,lm))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":nY,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*n9,"packed_bytes":n9,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":ja,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gU,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gU,"archive_pad_bytes":qw,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(k6,pw,
  hL,escaped),"trailer_hex":(tuple(k6.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(h5.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lm,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rI}
def cl(data,oD):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oD=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def ck(chars,oD):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oD=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def q6(seq,nZ="644",nR="primary",line_mode="lf",
 oD="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if nR=="short":
  member_name="X.DAT"
 elif nR=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nZ;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jc=f"begin {perm} {member_name}";jb=jc.encode()+eol
 oC=b"`"if oD=="backtick"else b" ";zero_line=oC+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lM=len(chunks);fz=[];nh=0;space_count=0;kI=[]
 for chunk in chunks:
  enc,pad,spaces=cl(chunk,oD);nh+=pad
  space_count+=spaces;fz.append(enc)
  if container_mode=="length_excluded":
   kI.append(enc)
  else:
   kI.append(bytes([32+len(chunk)])+enc)
 rI=b"".join(fz);encoded_chars=len(rI)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qk=container_mode in("no_header_end","header_end_excluded")
 k2=b""if qk else jb;k3=b""if qk else end_line
 body=b"".join(line+eol for line in kI)
 text=k2+body+zero_line+k3
 split={"header":0 if qk else 8*len(jc),"header_lf":0 if
  qk else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lM,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lM,"zero_line":8*len(zero_line),
  "end_line":0 if qk else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hG=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oC:
    length=raw[0]-32;rH=4*((length+2)//3)
    ku=ck(raw[1:1+rH],oD)
    if ku is None or length<1:
     ok=False
     break
    parts.append(ku[:length]);raw=raw[1+rH:]
   if raw!=oC:
    ok=False
   hG=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oC:
    ok=False;dK=lines
   else:
    dK=lines[:-1]
   if len(dK)!=lM:
    ok=False
   parts=[]
   for line in dK:
    if container_mode=="length_excluded":
     ku=ck(line,oD)
     if ku is None:
      ok=False;ku=b""
     parts.append(ku)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     ku=ck(line[1:],oD)
     if ku is None:
      ok=False;ku=b""
     parts.append(ku[:length])
   hG=b"".join(parts)
   if container_mode=="length_excluded":
    hG=hG[:data_bytes]
  if hG!=payload:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"uue",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,int(perm),oD,chunk_size,
  data_bytes,lM,len(jb),encoded_chars,nh,byte_pad
  ,len(text),lM,lM,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jc.encode()),tuple(oC),tuple(b"end"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("chunks",
  lM),("encoded_chars",encoded_chars),("length_chars",lM)
  ,("text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nY,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nh,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nh,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nh,"archive_pad_bytes":nh,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lM,encoded_chars,nh,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"crc32":0,
  "archive_block_bytes":len(jb)+len(zero_line)+len(end_line),
  "dir_offset":len(jb),"dir_length":lM,"offsets":(len(
  jb),),"header_bytes":jb,"uue_text":text,"uue_data":
  payload,"uue_encoded":rI}
gc=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cn(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jO=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jO+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gc[group])
 return bytes(out),pad,jO
def cm(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gc:
    group=gc.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def q9(seq,nZ="644",nR="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if nR=="short":
  member_name="X.DAT"
 elif nR=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nZ;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jc=f"begin {perm} {member_name}";jb=jc.encode()+eol
 oC=b" "if alphabet_mode=="uue"else b"+";zero_line=oC+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lM=len(chunks);fz=[];nh=0;zero_count=0;kI=[]
 for chunk in chunks:
  enc,pad,zeros=cn(chunk,alphabet_mode);nh+=pad
  zero_count+=zeros;fz.append(enc)
  if container_mode=="length_excluded":
   kI.append(enc)
  else:
   if alphabet_mode=="uue":
    jg=bytes([32+len(chunk)])
   else:
    jg=gc[len(chunk):len(chunk)+1]
   kI.append(jg+enc)
 rI=b"".join(fz);encoded_chars=len(rI)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qk=container_mode in("no_header_end","header_end_excluded")
 k2=b""if qk else jb;k3=b""if qk else end_line
 body=b"".join(line+eol for line in kI)
 text=k2+body+zero_line+k3
 split={"header":0 if qk else 8*len(jc),"header_lf":0 if
  qk else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lM,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lM,"zero_line":8*len(zero_line),
  "end_line":0 if qk else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hG=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oC:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gc:
     length=gc.index(raw[0])
    else:
     length= -1
    rH=4*((length+2)//3)
    ku=cm(raw[1:1+rH],alphabet_mode)
    if ku is None or length<1:
     ok=False
     break
    parts.append(ku[:length]);raw=raw[1+rH:]
   if raw!=oC:
    ok=False
   hG=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oC:
    ok=False;dK=lines
   else:
    dK=lines[:-1]
   if len(dK)!=lM:
    ok=False
   parts=[]
   for line in dK:
    if container_mode=="length_excluded":
     ku=cm(line,alphabet_mode)
     if ku is None:
      ok=False;ku=b""
     parts.append(ku)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gc:
      length=gc.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     ku=cm(line[1:],alphabet_mode)
     if ku is None:
      ok=False;ku=b""
     parts.append(ku[:length])
   hG=b"".join(parts)
   if container_mode=="length_excluded":
    hG=hG[:data_bytes]
  if hG!=payload:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"xxe",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lM,len(jb),encoded_chars,nh,byte_pad
  ,len(text),lM,lM,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jc.encode()),tuple(oC),tuple(b"end"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("chunks",
  lM),("encoded_chars",encoded_chars),("length_chars",lM)
  ,("text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nY,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nh,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nh,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nh,"archive_pad_bytes":nh,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lM,encoded_chars,nh,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"crc32":0,
  "archive_block_bytes":len(jb)+len(zero_line)+len(end_line),
  "dir_offset":len(jb),"dir_length":lM,"offsets":(len(
  jb),),"header_bytes":jb,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rI,"xxe_alphabet":gc}
def gI(payload,line_size,iU,container_mode):
 pr={0,10,13,61}
 if iU=="tab":
  pr=pr|{9}
 emitted=bytearray();ou=0;rM=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pd=len(emitted)%line_size==0
  lq=(pd and c in(32,46)and iU!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);ou+=1
  elif c in pr or lq:
   emitted.append(61);emitted.append((c+64)%256);rM+=1
   if lq and c not in pr:
    line_start_escapes+=1
  else:
   emitted.append(c);ou+=1
 return(bytes(emitted),ou,rM,line_start_escapes)
def bw(emitted,container_mode):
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
def oA(seq,line_size=128,nR="primary",line_mode="crlf",
 iU="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gy(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mJ(v))if v else 0
 if nR=="short":
  member_name="X.DAT"
 elif nR=="lower":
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
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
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
  jc=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jc=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 i5=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  i5+=f" pcrc32={crc32:08x}"
 jb=jc.encode()+eol;i4=i5.encode()+eol
 emitted,ou,rM,line_start_escapes=gI(payload,
  line_size,iU,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"unescaped_bytes":8*ou,
  "escape_introducers":8*(rM-line_start_escapes),"escaped_bytes":8*(
  rM-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*nT,"footer":0 if qk else 8
  *len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   if f"size={data_bytes}"not in jc:
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   if f"crc32={crc32:08x}"not in i5:
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;n6=len(emitted)
   while n6>0:
    take=min(line_size,n6);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);n6-=take
   if pos!=len(raw):
    ok=False
   he=b"".join(parts)
  elif not eol:
   he=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   he=b"".join(rows)
  if he!=emitted:
   ok=False
  hG=bw(he,container_mode)
  if hG is None:
   ok=False;hG=b""
  if hG!=payload:
   ok=False
  if binascii.crc32(hG)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"yenc",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,iU,line_size,
  data_bytes,nT,len(jb),len(emitted),rM,byte_pad,len
  (text),ou,nT,len(emitted),len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("emitted_bytes",len(emitted)),("escape_count",rM),(
  "text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rM,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rM,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rM,"archive_pad_bytes":rM,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(emitted),rM,
  line_start_escapes),"trailer_hex":(tuple(i4),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jb),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jb),
  "main_block":len(jb),"file_block":len(jb),"crc32":
  crc32,"archive_block_bytes":len(jb)+len(i4),
  "dir_offset":len(jb),"dir_length":nT,"offsets":(len(
  jb),),"header_bytes":jb,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oN=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
oO=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def en(payload,alphabet_mode,hF,container_mode):
 alphabet=oO if alphabet_mode=="urlsafe"else oN;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kH=len(chars);lR=(-kH)%4
 if hF=="none"or container_mode=="padding_excluded":
  nV=0
 else:
  nV=lR
 rI=("".join(chars)+"="*nV).encode()
 return rI,kH,nV
def a8(rI,alphabet_mode):
 alphabet=oO if alphabet_mode=="urlsafe"else oN
 try:
  text=rI.decode("ascii")
 except Exception:
  return None
 qW=text.rstrip("=");nV=len(text)-len(qW)
 if nV>2 or"="in qW:
  return None
 if nV and len(text)%4:
  return None
 if len(qW)%4==1:
  return None
 if any(c not in alphabet for c in qW):
  return None
 padded=qW+"="*((-len(qW))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iz(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,nV=en(payload,alphabet_mode,
  hF,container_mode)
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"encoded_data_chars":8*kH,
  "padding_chars":8*nV,"encoded_line_crlfs":8*len(eol)*nT,
  "footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=a8(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"base64",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,len(rI),len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("padding_count",nV),(
  "text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"base64_text":text,"base64_data":payload,"base64_encoded":
  rI}
oL=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oJ=("0123456789ABCDEFGHIJKLMNOPQRSTUV");mo={0:0,1:2,2:4,3:5,4:7,5:8}
oK={0:0,2:6,4:4,5:3,7:1}
def ej(payload,alphabet_mode,hF,container_mode):
 alphabet=oJ if alphabet_mode=="hex"else oL;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mo[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kH=len(chars);lR=(-kH)%8
 if hF=="none"or container_mode=="padding_excluded":
  nV=0
 else:
  nV=lR
 rI=("".join(chars)+"="*nV).encode()
 return rI,kH,nV
def a4(rI,alphabet_mode):
 alphabet=oJ if alphabet_mode=="hex"else oL
 try:
  text=rI.decode("ascii").upper()
 except Exception:
  return None
 qW=text.rstrip("=");nV=len(text)-len(qW)
 if"="in qW:
  return None
 rem=len(qW)%8
 if rem not in oK:
  return None
 if nV and(len(text)%8 or nV!=oK[rem]):
  return None
 if any(c not in alphabet for c in qW):
  return None
 padded=qW+"="*((-len(qW))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iv(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,nV=ej(payload,alphabet_mode,
  hF,container_mode)
 if label_mode=="lower_encoded":
  rI=rI.lower()
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"encoded_data_chars":8*kH,
  "padding_chars":8*nV,"encoded_line_crlfs":8*len(eol)*nT,
  "footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=a4(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"base32",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,len(rI),len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("padding_count",nV),(
  "text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"base32_text":text,"base32_data":payload,"base32_encoded":
  rI}
_B16="0123456789ABCDEF";jQ="0123456789abcdef"
def eh(payload,alphabet_mode,hF,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rI="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rI=" ".join(pairs)
 elif alphabet_mode=="colon":
  rI=":".join(pairs)
 elif alphabet_mode=="0x":
  rI="".join("0x"+p for p in pairs)
 else:
  rI="".join(pairs)
 raw=rI.encode()
 return raw,len(raw),0
def a3(rI,alphabet_mode):
 try:
  text=rI.decode("ascii")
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
 alphabet=jQ if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def iu(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,nV=eh(payload,alphabet_mode,
  hF,container_mode)
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"encoded_data_chars":8*kH,
  "padding_chars":8*nV,"encoded_line_crlfs":8*len(eol)*nT,
  "footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=a3(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"base16",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,len(rI),len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("padding_count",nV),(
  "text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"base16_text":text,"base16_data":payload,"base16_encoded":
  rI}
def ep(payload,alphabet_mode):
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
def eo(payload,alphabet_mode,hF,container_mode):
 groups=ep(payload,alphabet_mode)
 if alphabet_mode=="space":
  rI=b" ".join(groups)
 else:
  rI=b"".join(groups)
 return rI,len(rI),0
def a9(rI,alphabet_mode):
 try:
  text=rI.decode("ascii")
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
   if ep(raw,"primary")[0].decode()!=group:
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
def iA(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jc="<~";i5="~>"
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,nV=eo(payload,alphabet_mode,
  hF,container_mode)
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"encoded_data_chars":8*kH,
  "padding_chars":8*nV,"encoded_line_crlfs":8*len(eol)*nT,
  "footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=a9(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"base85",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,len(rI),len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("padding_count",nV),(
  "text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"base85_text":text,"base85_data":payload,"base85_encoded":
  rI}
oM=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
h3=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
h4=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cG(alphabet_mode):
 if alphabet_mode=="flickr":
  return h3
 if alphabet_mode=="ripple":
  return h4
 return oM
def el(payload,alphabet_mode,hF,container_mode):
 alpha=cG(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jG="".join(reversed(digits));rI=alpha[0]*zeros+jG
 if alphabet_mode=="space":
  groups=[rI[i:i+8]for i in range(0,len(rI),8)];rI=" ".join(groups)
 raw=rI.encode()
 return raw,len(raw)-zeros,zeros
def a6(rI,alphabet_mode):
 try:
  text=rI.decode("ascii")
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
 alpha=cG(alphabet_mode)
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
def ix(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,nV=el(payload,alphabet_mode,
  hF,container_mode)
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"encoded_data_chars":8*kH,
  "padding_chars":8*nV,"encoded_line_crlfs":8*len(eol)*nT,
  "footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=a6(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"base58",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,len(rI),len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("padding_count",nV),(
  "text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"base58_text":text,"base58_data":payload,"base58_encoded":
  rI}
ge=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
jT=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
jS=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cH(alphabet_mode):
 if alphabet_mode=="upper":
  return jT
 if alphabet_mode=="lower":
  return jS
 return ge
def em(payload,alphabet_mode,hF,container_mode):
 alpha=cH(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jG="".join(reversed(digits));rI=alpha[0]*zeros+jG
 if alphabet_mode=="space":
  groups=[rI[i:i+8]for i in range(0,len(rI),8)];rI=" ".join(groups)
 raw=rI.encode()
 return raw,len(raw)-zeros,zeros
def a7(rI,alphabet_mode):
 try:
  text=rI.decode("ascii")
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
 alpha=cH(alphabet_mode)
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
def iy(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,nV=em(payload,alphabet_mode,
  hF,container_mode)
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"encoded_data_chars":8*kH,
  "padding_chars":8*nV,"encoded_line_crlfs":8*len(eol)*nT,
  "footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=a7(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"base62",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,len(rI),len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("padding_count",nV),(
  "text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"base62_text":text,"base62_data":payload,"base62_encoded":
  rI}
jR=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def ek(payload,alphabet_mode,hF,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jR[d]for d in digits);i+=2
 k4=len(chars);hP=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jR[d]for d in digits);hP=2
 rI="".join(chars)
 if alphabet_mode=="space":
  groups=[rI[j:j+8]for j in range(0,len(rI),8)];rI=" ".join(groups)
  if groups:
   k4+=len(groups)-1
 raw=rI.encode()
 return raw,k4,hP
def a5(rI,alphabet_mode):
 try:
  text=rI.decode("ascii")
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
 if any(c not in jR for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jR.index(c)for c in text];raw=bytearray()
 pL=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pL,3):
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
def iw(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,nV=ek(payload,alphabet_mode,
  hF,container_mode)
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"full_pair_chars":8*kH,
  "final_single_byte_chars":8*nV,"encoded_line_crlfs":8*len(eol)*
  nT,"footer":0 if qk else 8*len(i5),"footer_crlf":
  0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=a5(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"base45",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,rI.count(b" "),len(i4),len
  (i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("final_single_byte_chars",
  nV),("space_chars",rI.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"base45_text":text,"space_chars":rI.count(b" "),
  "base45_data":payload,"base45_encoded":rI}
jX=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def im(payload,alphabet_mode,hF,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 nV=(-len(data))%4;padded=data+bytes(nV);chars=[]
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
  chars.extend(jX[d]for d in digits)
 rI="".join(chars)
 if alphabet_mode=="space":
  groups=[rI[j:j+8]for j in range(0,len(rI),8)];rI=" ".join(groups)
 raw=rI.encode()
 return raw,len(raw),nV
def bI(rI,alphabet_mode):
 try:
  text=rI.decode("ascii")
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
 if any(c not in jX for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[jX.index(c)for c in text];raw=bytearray()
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
def rb(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,nV=im(payload,alphabet_mode,
  hF,container_mode)
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"encoded_chars":8*kH,
  "encoded_line_crlfs":8*len(eol)*nT,"footer":0 if qk else 8
  *len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=bI(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)<kQ:
   ok=False
  if any(hG[kQ:]):
   ok=False
  hG=hG[:kQ]
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"z85",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,rI.count(b" "),len(i4),len
  (i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("zero_pad_bytes",nV),
  ("space_chars",rI.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"z85_text":text,"space_chars":rI.count(b" "),
  "z85_data":payload,"z85_encoded":rI}
e6=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def e9(mode):
 if mode=="rev_alpha":
  return e6[::-1]
 return e6
def bP(data,mode):
 alpha=e9(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eq(payload,alphabet_mode,hF,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rI,stats=bP(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rI[j:j+8]for j in range(0,len(rI),8)];rI=" ".join(groups)
 raw=rI.encode()
 return raw,len(raw),stats
def ba(rI,alphabet_mode):
 try:
  text=rI.decode("ascii")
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
 alpha=e9(alphabet_mode)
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
 back=bytes(raw);again,_stats=bP(back,alphabet_mode)
 if again!=text:
  return None
 return back
def iB(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats=eq(payload,alphabet_mode,
  hF,container_mode)
 (rq,rr,pair_count,final_n,final_b,nV)=stats
 if line_size:
  lines=[rI[i:i+line_size]for i in range(0,len(rI),line_size)]
 else:
  lines=[rI]if rI else[]
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=b"".join(line+eol for line in lines)
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"encoded_chars":8*kH,
  "encoded_line_crlfs":8*len(eol)*nT,"footer":0 if qk else 8
  *len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  if not eol:
   hf=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nT:
    ok=False
   hf=b"".join(rows)
  if hf!=rI:
   ok=False
  hG=ba(hf,alphabet_mode)
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"base91",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),len(rI),nV,byte_pad,
  len(text),kH,nT,rI.count(b" "),len(i4),len
  (i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",len(rI)),("final_flush_chars",
  nV),("space_chars",rI.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rq),("chunk14_count",rr),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,len(rI),nV,kH)
  ,"trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"base91_text":text,"space_chars":rI.count(b" "),
  "base91_data":payload,"base91_encoded":rI}
def ii(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=ii(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mv(data,i,cur,limit,mode):
 b=data[i];ln=ii(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def ez(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mv(data,i,len(cur),limit,mode)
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
def kc(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ez(data,alphabet_mode,line_size,eol)
def dv(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nw):
   return None
  po=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rw=row[:-1]
   else:
    rw=row
   if rw[-1:]in(b" ",b"\t"):
    return None
   po.append(rw)
 else:
  po=[];pos=0
  for j,ln in enumerate(nw):
   rw=body[pos:pos+ln]
   if len(rw)!=ln:
    return None
   pos+=ln
   if j<len(nw)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rw[-1:]in(b" ",b"\t"):
    return None
   po.append(rw)
  if pos!=len(body):
   return None
 if[len(c)for c in po]!=nw:
  return None
 text=b"".join(po)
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
 back=bytes(out);again,_c,_s,_l=ez(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sr(seq,line_size=76,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=kc(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"literal_chars":8*ny,"escaped_triplets"
  :24*na,"literal_space_tab":8*ji,"escaped_space_tab":24*
  iV,"soft_breaks":8*nV,"soft_break_crlfs":8*len(eol)*
  nV,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qk
  else 8*len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=dv(hf,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"qp",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("soft_breaks",nV),(
  "literal_space_tab",ji),("text_bytes",len(text)),(
  "literal_count",ny),("escaped_count",na),(
  "escaped_space_tab",iV),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"qp_text":text,"space_chars":ji,"qp_data":payload,
  "qp_encoded":rI}
jV=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
oP=set(b"!$&'()*+,;=")
def gs(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jV:
  return True
 if mode=="subdelims"and byte in oP:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kb(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gs(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def du(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kb(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 nV=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],nV,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def ih(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return du(data,alphabet_mode,line_size,eol)
def cO(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nw):
   return None
  po=rows
 else:
  po=[];pos=0
  for ln in nw:
   rw=body[pos:pos+ln]
   if len(rw)!=ln:
    return None
   pos+=ln;po.append(rw)
  if pos!=len(body):
   return None
 if[len(c)for c in po]!=nw:
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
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
  elif gs(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=du(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qy(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=ih(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"literal_chars":8*ny,"percent_triplets"
  :24*na,"line_crlfs":8*len(eol)*nV,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qk else 8*len(i5),
  "footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=cO(hf,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1)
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"pct",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "space_count",ji),("text_bytes",len(text)),("literal_count",
  ny),("escaped_count",na),("plus_count",iV),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"pct_text":text,"space_chars":ji,"pct_data":
  payload,"pct_encoded":rI}
def gw(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gv(data,mode):
 offset=gw(mode)
 return"".join(chr(offset+byte)for byte in data)
def ey(data,mode):
 mapped=gv(data,mode)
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
def cP(data,mode,line_size,eol):
 raw=ey(data,mode);mapped=gv(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qm=len(mapped)-basic
 rT=raw.count(b"-");hh=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qm,rT,hh,nV,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gu(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cP(data,alphabet_mode,line_size,eol)
def ca(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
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
 offset=gw(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cP(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n1(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=gu(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"punycode_body_chars":8*(kH-
  ji),"delimiter_hyphens":8*ji,"line_crlfs":8*len(eol)*
  nV,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qk
  else 8*len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=ca(hf,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"puny",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "delimiter_hyphens",ji),("text_bytes",len(text)),(
  "basic_count",ny),("nonbasic_count",na),(
  "first_hyphen_pos",iV),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"puny_text":text,"hyphen_chars":ji,"puny_data":
  payload,"puny_encoded":rI}
def gH(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gG(data,mode):
 offset=gH(mode)
 return"".join(chr(offset+byte)for byte in data)
ri=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gD(ch,mode):
 if mode=="optional":
  return ch in ri
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gF(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in ri:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in ri and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def eE(data,mode):
 mapped=gG(data,mode)
 if mode=="optional":
  return gF(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kg(raw,mode):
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
def cW(data,mode,line_size,eol):
 raw=eE(data,mode);mapped=gG(data,mode)
 direct=sum(1 for ch in mapped if gD(ch,mode));sI=len(mapped)-direct
 starts,terms=kg(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sI,len(starts),starts[0]if starts else-1,nV,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cW(data,alphabet_mode,line_size,eol)
def cj(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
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
 offset=gH(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ov(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=gE(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"utf7_body_chars":8*(kH-ji-
  l7),"shift_starts":8*ji,"shift_terminators":8*
  l7,"line_crlfs":8*len(eol)*nV,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qk else 8*len(i5),
  "footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=cj(hf,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"utf7",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "shift_starts",ji),("text_bytes",len(text)),("direct_count",
  ny),("shifted_count",na),("first_shift_pos",iV),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",l7),("shift_start_positions",oh),(
  "shift_terminator_positions",q1))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"utf7_text":text,"shift_chars":ji,"utf7_data":
  payload,"utf7_encoded":rI}
def gC(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gB(byte,mode):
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
def eD(data,mode):
 return"".join(gB(byte,mode)for byte in data).encode("ascii")
def kf(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nl=0;i=0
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
    nl+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 mD=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-mD-u_count-nl
 return(mD,u_count,esc,first,nl,tuple(dist),other)
def cV(data,mode,line_size,eol):
 raw=eD(data,mode)
 (mD,u_count,esc,first,nl,dist,other)=kf(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mD,u_count,esc,first,nV,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nl,
  dist,other)
 return body,encoded_chars,stats,lines
def gA(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cV(data,alphabet_mode,line_size,eol)
def cg(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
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
 back=bytes(out);again,_c,_s,_l=cV(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ot(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=gA(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"backslash_chars":8*ny,"u_chars":8*
  na,"hex_digit_chars":8*l7,"other_body_chars":8*q1,
  "line_crlfs":8*len(eol)*nV,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=cg(hf,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"uesc",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("backslash_count"
  ,ny),("u_count",na),("first_escape_pos",iV),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",l7),("hex_digit_distribution",oh),(
  "other_body_chars",q1))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"uesc_text":text,"escape_chars":ji,"uesc_data":
  payload,"uesc_encoded":rI}
def gm(byte,mode):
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
def ev(data,mode):
 return"".join(gm(byte,mode)for byte in data).encode("ascii")
def ff(mode):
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
def j4(raw,mode):
 dist=[0]*16;ent=0;first= -1;nl=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=ff(mode);i=0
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
     nl+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nl-semi
 return(amp,hash_count,ent,first,nl,tuple(dist),other,x_count,semi
  )
def cM(data,mode,line_size,eol):
 raw=ev(data,mode)
 (amp,hash_count,ent,first,nl,dist,other,x_count,semi)=j4(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,nV,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nl,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gl(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cM(data,alphabet_mode,line_size,eol)
def b7(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ff(mode)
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
 back=bytes(out);again,_c,_s,_l=cM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nk(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=gl(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,x_count,
  lY)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"ampersand_chars":8*ny,"hash_chars":8*
  na,"x_chars":8*x_count,"hex_digit_chars":8*l7,
  "semicolon_chars":8*lY,"other_body_chars":8*q1,
  "line_crlfs":8*len(eol)*nV,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=b7(hf,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"hent",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "entity_count",ji),("text_bytes",len(text)),("ampersand_count"
  ,ny),("hash_count",na),("first_entity_pos",iV),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",l7),("hex_digit_distribution",oh),(
  "other_body_chars",q1),("x_count",x_count),("semicolon_count",
  lY),("body_chars",kH))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"hent_text":text,"entity_chars":ji,"hent_data":
  payload,"hent_encoded":rI}
def ia(byte,mode):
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
def fa(data,mode):
 return"".join(ia(byte,mode)for byte in data).encode("ascii")
def gk(mode):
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
def mq(raw,mode):
 dist=[0]*16;ent=0;first= -1;nl=0;mD=0;rY=0;space=0
 pat=gk(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mD+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));rY+=lead
   for c in digits:
    nl+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mD-nl-space
 return(mD,rY,ent,first,nl,tuple(dist),other,space,
  nl-rY)
def dl(data,mode,line_size,eol):
 raw=fa(data,mode)
 (mD,rY,ent,first,nl,dist,other,space,qJ)=mq(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mD,rY,ent,first,nV,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nl,
  dist,other,space,qJ)
 return body,encoded_chars,stats,lines
def h9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dl(data,alphabet_mode,line_size,eol)
def cJ(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gk(mode)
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
 back=bytes(out);again,_c,_s,_l=dl(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pt(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=h9(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,x_count,
  lY)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"backslash_chars":8*ny,
  "leading_zero_hex_digit_chars":8*na,"other_hex_digit_chars":8*
  lY,"space_chars":8*x_count,"other_body_chars":8*q1,
  "line_crlfs":8*len(eol)*nV,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=cJ(hf,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"css",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("backslash_count"
  ,ny),("leading_zero_hex_digit_count",na),(
  "first_escape_pos",iV),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",l7),(
  "hex_digit_distribution",oh),("other_body_chars",q1),(
  "space_count",x_count),("other_hex_digit_count",lY),(
  "body_chars",kH))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"css_text":text,"escape_chars":ji,"css_data":
  payload,"css_encoded":rI}
def j8(byte,mode):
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
def gp(data,mode):
 return"".join(j8(byte,mode)for byte in data).encode("ascii")
def ie(mode):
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
def o2(raw,mode):
 dist=[0]*16;ent=0;first= -1;nl=0;mD=0;u_count=0;brace=0;nd=0
 pat=ie(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mD+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nd+=1
   for c in digits:
    nl+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mD-u_count-brace-nl
 return(mD,u_count,ent,first,nl,tuple(dist),other,brace,
  nd)
def ew(data,mode,line_size,eol):
 raw=gp(data,mode)
 (mD,u_count,ent,first,nl,dist,other,brace,nd)=o2(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mD,u_count,ent,first,nV,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nl,
  dist,other,brace,nd)
 return body,encoded_chars,stats,lines
def j7(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ew(data,alphabet_mode,line_size,eol)
def dr(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ie(mode)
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
 back=bytes(out);again,_c,_s,_l=ew(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rW(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=j7(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,x_count,
  lY)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"backslash_chars":8*ny,"u_chars":8*
  na,"brace_chars":8*x_count,"hex_digit_chars":8*l7,
  "other_body_chars":8*q1,"line_crlfs":8*len(eol)*nV,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qk else 8*
  len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=dr(hf,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"js",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("backslash_count"
  ,ny),("u_count",na),("first_escape_pos",iV),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",l7),("hex_digit_distribution",oh),(
  "other_body_chars",q1),("brace_count",x_count),(
  "first_hex_digit_one_count",lY),("body_chars",kH))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"js_text":text,"escape_chars":ji,"js_data":payload
  ,"js_encoded":rI}
def fn(byte,mode):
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
def dB(data,mode):
 return"".join(fn(byte,mode)for byte in data).encode("ascii")
def eB(mode):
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
def ij(raw,mode):
 dist=[0]*16;ent=0;first= -1;nl=0;mD=0;x_count=0;brace=0;nd=0
 pat=eB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mD+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nd+=1
   for c in digits:
    nl+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mD-x_count-brace-nl
 return(mD,x_count,ent,first,nl,tuple(dist),other,brace,
  nd)
def cd(data,mode,line_size,eol):
 raw=dB(data,mode)
 (mD,x_count,ent,first,nl,dist,other,brace,nd)=ij(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mD,x_count,ent,first,nV,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nl,
  dist,other,brace,nd)
 return body,encoded_chars,stats,lines
def fm(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cd(data,alphabet_mode,line_size,eol)
def bY(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eB(mode)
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
 back=bytes(out);again,_c,_s,_l=cd(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lV(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=fm(payload,alphabet_mode,
  line_size,eol)
 (ny,na,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,x_count,
  lY)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"backslash_chars":8*ny,"x_chars":8*
  na,"brace_chars":8*x_count,"hex_digit_chars":8*l7,
  "other_body_chars":8*q1,"line_crlfs":8*len(eol)*nV,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qk else 8*
  len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=bY(hf,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"regex",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("backslash_count"
  ,ny),("x_count",na),("first_escape_pos",iV),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",l7),("hex_digit_distribution",oh),(
  "other_body_chars",q1),("brace_count",x_count),(
  "first_hex_digit_one_count",lY),("body_chars",kH))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"regex_text":text,"escape_chars":ji,"regex_data":
  payload,"regex_encoded":rI}
ed={}
def rg(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gd(packed_bytes,n,coder="lzma2",nR="identifiers",bcj
 =False,iX=False,files=1,folders=None,fI=None,
 hj=None):
 if folders is None:
  folders=1;fI=[packed_bytes];hj=[n]
 pack=(1+rg(0)+rg(folders)+1+sum(rg(x)for x in
  fI)+1+1+4*folders+1)
 if coder=="lzma1":
  g2=1+3+rg(5)+5
 elif coder=="copy":
  g2=1+1
 else:
  g2=1+1+rg(1)+1
 if bcj:
  g2+=1+4
 unpack=(1+1+rg(folders)+1+folders*(rg(2 if bcj else 1)+
  g2)+1+sum(rg(x)for x in hj)+(rg(n)if bcj
  else 0)+1+1+4*folders+1)
 if nR=="none":
  name_prop=0;name_bytes=0
 elif nR=="x":
  name_bytes=4;name_prop=1+rg(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rg(1+24*files)+1+24*files
 kX=(1+rg(files)+name_prop+(32 if iX else 0)+1)
 total=1+1+pack+unpack+1+kX+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":kX,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jD(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jK=False,qG=4,coder="lzma2",
 container_mode="primary",nR="identifiers",solid=None,bcj=False,
 iX=False):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 wlit=max(1,mJ(v))if v else 0
 m3=chunk_size if coder=="lzma2"else max(1,n)
 kz=[seq[i:i+m3]for i in range(0,n,m3)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;df=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;dS=0;hE=0
 packed_bits=0;kG=0;decoded=[];ok=True;fI=[]
 for ci,chunk in enumerate(kz):
  base=ci*m3;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;ja=0;counts["uncompressed_chunk"]+=1
   kG+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kG))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hE+=pad;packed_bits+=payload+pad
   fI.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,ja,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=ka(chunk,i,window,max_len,overlap,jK)
   hd=ell<min_match
   if lazy and not hd and i+1<m:
    pD,_dn=ka(chunk,i+1,window,max_len,overlap,jK)
    if pD>=ell+1:
     hd=True
   if hd:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qG>0 else[];tokens=[];l8=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pX=mJ(ell)
    if qG>0 and arg in ring:
     slot=ring.index(arg);charge=4+pX;tkind="rep_match"
    else:
     slot= -1;charge=20+pX;tkind="explicit_match"
    if qG>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qG:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   l8+=charge
  if coder=="lzma1":
   choice="lzma";ja=0;payload=l8+32;pad=(-payload)%8;sF=0
   reset="lzma1"
  else:
   hw=l8+32;qa=(-hw)%8;e4=m*wlit
   mb=(-e4)%8
   if 48+hw+qa<=24+e4+mb:
    choice="lzma"
   else:
    choice="uncompressed"
   sF=(24+e4+mb-(48+hw+qa))
   if choice=="lzma":
    ja=48;payload=hw;pad=qa;reset="dict+state+props"
   else:
    ja=24;payload=e4;pad=mb;reset="uncompressed"
    sF= -sF
  chunk_headers+=ja;hE+=pad;packed_bits+=ja+payload+pad
  fI.append((ja+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   ja,payload,pad,sF))
  if choice=="lzma":
   df+=l8;dS+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    kG+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kG))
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
   uncomp_bits+=payload;kG+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kG))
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
 if solid=="nonsolid"and len(kz)>1:
  end_control=8*len(kz)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gd(packed_bytes,n,coder=coder,nR=nR,bcj=
   bcj,iX=iX,files=files,folders=len(kz)or 1,
   fI=fI or[0],hj=[len(c)for c in
   kz]or[0])
 else:
  meta=gd(packed_bytes,n,coder=coder,nR=nR,bcj=
   bcj,iX=iX,files=files)
 signature=256;fS=8*meta["bytes"]
 if container_mode=="encoded_header":
  rQ=meta["bytes"];fL=24+8*rQ+8
  enc=gd(fL//8,rQ);m6=1+enc["pack"]+enc["unpack"]+1
  fS=8*m6+fL
  meta=dict(meta,bytes=m6,encoded_header_packed=fL)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fS=0
 elif container_mode=="no_container":
  signature=0;fS=0
 f6=df+uncomp_bits
 split={"signature":signature,"metadata":fS,"chunk_headers":
  chunk_headers,"tokens":f6,"end_marker":dS,
  "padding":hE,"end_control":end_control}
 total=sum(split.values());payload=f6+dS;header=total-payload
 fixed=total-f6
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kz),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
ed={}
def fp(byte,mode):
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
def dC(data,mode):
 return"".join(fp(byte,mode)for byte in data).encode("ascii")
def eC(mode):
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
def ik(raw,mode):
 dist=[0]*16;ent=0;first= -1;nl=0;dollar=0;quote=0;mD=0;u_count=0
 zero=0;one=0;pat=eC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mD+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nl+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mD-u_count-zero-one-nl
 return(dollar,quote,mD,u_count,zero,one,ent,first,nl,tuple
  (dist),other)
def ce(data,mode,line_size,eol):
 raw=dC(data,mode)
 (dollar,quote,mD,u_count,zero,one,ent,first,nl,dist,other)\
  =ik(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mD,u_count,zero,one,ent,first,nV,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nl,dist,other)
 return body,encoded_chars,stats,lines
def fo(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ce(data,alphabet_mode,line_size,eol)
def bZ(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eC(mode)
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
 back=bytes(out);again,_c,_s,_l=ce(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def l0(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=fo(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,ny,u_count,zero_count,one_count,
  ji,iV,nV,j2,max_line_len,mean_line_len
  ,l7,oh,q1)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*ny,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  l7,"other_body_chars":8*q1,"line_crlfs":8*len(eol)*
  nV,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qk
  else 8*len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=bZ(hf,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"shell",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",ny)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",iV),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",l7),(
  "hex_digit_distribution",oh),("other_body_chars",q1),(
  "body_chars",kH))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"shell_text":text,"escape_chars":ji,"shell_data":
  payload,"shell_encoded":rI}
gg=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fj(byte,mode):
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
def dt(data,mode):
 return"".join(fj(byte,mode)for byte in data).encode("ascii")
def ex(mode):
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
def ig(raw,mode):
 lP=mode in gg;dist=[0]*(8 if lP else 16);ent=0;first= -1
 dollar=0;quote=0;mD=0;u_count=0;x_count=0;jn=0;nl=0
 pat=ex(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mD+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lP:
    jn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nl+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mD-u_count-x_count-jn-nl
 return(dollar,quote,mD,u_count,x_count,jn,ent,first,
  nl,tuple(dist),other)
def b9(data,mode,line_size,eol):
 raw=dt(data,mode)
 (dollar,quote,mD,u_count,x_count,jn,ent,first,nl,
  dist,other)=ig(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fj(byte,mode).encode("ascii")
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
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mD,u_count,x_count,jn,ent,first,
  nV,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nl,dist,other)
 return body,encoded_chars,stats,lines
def fi(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b9(data,alphabet_mode,line_size,eol)
def bT(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ex(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gg:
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
 back=bytes(out);again,_c,_s,_l=b9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lO(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=fi(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,ny,u_count,x_count,octal_digit_count,
  ji,iV,nV,j2,max_line_len,mean_line_len
  ,l7,oh,q1)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*ny,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  l7,"other_body_chars":8*q1,"line_crlfs":8*len(eol)*
  nV,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qk
  else 8*len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=bT(hf,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"octal",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",ny)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iV),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  l7),("digit_distribution",oh),("other_body_chars",
  q1),("body_chars",kH))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"octal_text":text,"escape_chars":ji,"octal_data":
  payload,"octal_encoded":rI}
cF=("octalesc",)
def ic(byte,mode):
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
def fg(data,mode):
 return"".join(ic(byte,mode)for byte in data).encode("ascii")
def gn(mode):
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
def ms(raw,mode):
 lP=mode in cF;dist=[0]*(8 if lP else 16);ent=0
 first= -1;dollar=0;quote=0;mD=0;u_count=0;x_count=0;jn=0;nl=0
 pat=gn(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mD+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lP:
    jn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nl+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mD-u_count-x_count-jn-nl
 return(dollar,quote,mD,u_count,x_count,jn,ent,first,
  nl,tuple(dist),other)
def dp(data,mode,line_size,eol):
 raw=fg(data,mode)
 (dollar,quote,mD,u_count,x_count,jn,ent,first,nl,
  dist,other)=ms(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ic(byte,mode).encode("ascii")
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
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mD,u_count,x_count,jn,ent,first,
  nV,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nl,dist,other)
 return body,encoded_chars,stats,lines
def ib(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dp(data,alphabet_mode,line_size,eol)
def cN(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gn(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cF:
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
 back=bytes(out);again,_c,_s,_l=dp(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pO(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=ib(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,ny,u_count,x_count,octal_digit_count,
  ji,iV,nV,j2,max_line_len,mean_line_len
  ,l7,oh,q1)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*ny,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  l7,"other_body_chars":8*q1,"line_crlfs":8*len(eol)*
  nV,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qk
  else 8*len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=cN(hf,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"hex",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",ny)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iV),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  l7),("digit_distribution",oh),("other_body_chars",
  q1),("body_chars",kH))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"hex_text":text,"escape_chars":ji,"hex_data":
  payload,"hex_encoded":rI}
e7=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bx=("octalesc",)
def et(byte,mode):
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
def cI(data,mode):
 return"".join(et(byte,mode)for byte in data).encode("ascii")
def dj(mode):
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
def er(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gi(raw,mode):
 iF=mode in e7;lP=mode in bx
 if iF:
  dist=[0]*2
 elif lP:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;mD=0;zero_count=0;x_count=0
 jn=0;nl=0;gV=0;pat=dj(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=er(m,mode);b_count+=token.count(98)
   mD+=token.count(92);x_count+=token.count(120)
   if iF:
    gV+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lP:
    jn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nl+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-mD-zero_count-x_count-jn\
  -nl
 return(b_count,one_count,mD,zero_count,x_count,jn,ent,
  first,nl,tuple(dist),other,gV)
def bQ(data,mode,line_size,eol):
 raw=cI(data,mode)
 (b_count,one_count,mD,zero_count,x_count,jn,ent,first,
  nl,dist,other,gV)=gi(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=et(byte,mode).encode("ascii")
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
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,mD,zero_count,x_count,jn,ent,
  first,nV,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nl,dist,other,gV)
 return body,encoded_chars,stats,lines
def es(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bQ(data,alphabet_mode,line_size,eol)
def by(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dj(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=er(m,mode)
   if mode in e7:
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
 back=bytes(out);again,_c,_s,_l=bQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iE(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=es(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,ny,zero_count,x_count,octal_digit_count,
  ji,iV,nV,j2,max_line_len,mean_line_len
  ,l7,oh,q1,binary_digit_count)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*ny,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*l7,"other_body_chars":8*q1,
  "line_crlfs":8*len(eol)*nV,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qk else 8*len(i5),"footer_crlf":0 if
  qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=by(hf,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"binary",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",ny),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",iV),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",l7),(
  "digit_distribution",oh),("other_body_chars",q1),(
  "body_chars",kH),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"binary_text":text,"escape_chars":ji,"binary_data"
  :payload,"binary_encoded":rI}
d9=("primary","boundary","check","minimal","chrprint")
bk=("primary","boundary","check","minimal","chrprint",
 "dent")
be=("binesc",);bl=("octalesc",)
def do(byte,mode):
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
def b5(data,mode):
 return"".join(do(byte,mode)for byte in data).encode("ascii"
  )
def cK(mode):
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
def dm(m,mode):
 return m.group(1)
def fb(raw,mode):
 g8=mode in bk;iF=mode in be
 lP=mode in bl
 if g8:
  dist=[0]*10
 elif iF:
  dist=[0]*2
 elif lP:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;mD=0;binary_digit_count=0
 x_count=0;jn=0;nl=0;pat=cK(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dm(m,mode);d_count+=token.count(100)
   mD+=token.count(92);x_count+=token.count(120)
   if g8:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iF:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif lP:
    jn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nl+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-mD-binary_digit_count-x_count\
  -jn-nl
 total_digit_count=decimal_digit_count+binary_digit_count+jn+nl
 return(d_count,decimal_digit_count,mD,binary_digit_count,x_count,
  jn,ent,first,nl,tuple(dist),other,total_digit_count)
def bz(data,mode,line_size,eol):
 raw=b5(data,mode)
 (d_count,decimal_digit_count,mD,binary_digit_count,x_count,
  jn,ent,first,nl,dist,other,total_digit_count)=fb(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=do(byte,mode).encode("ascii")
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
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,mD,binary_digit_count,x_count,
  jn,ent,first,nV,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nl,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dn(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bz(data,alphabet_mode,line_size,eol)
def bq(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cK(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dm(m,mode)
   if mode in d9:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in be:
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
 back=bytes(out);again,_c,_s,_l=bz(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def g7(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=dn(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,ny,binary_digit_count,x_count,
  octal_digit_count,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,
  total_digit_count)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*ny,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*l7,"other_body_chars":8*
  q1,"line_crlfs":8*len(eol)*nV,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qk else 8*len(i5),
  "footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=bq(hf,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"decimal",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  ny),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iV),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",l7),("digit_distribution",
  oh),("other_body_chars",q1),("body_chars",kH),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"decimal_text":text,"escape_chars":ji,
  "decimal_data":payload,"decimal_encoded":rI}
eg=("primary","boundary","check","minimal","chrprint")
bo=("primary","boundary","check","minimal","chrprint")
a2=("descesc","dent");bg=("binesc",)
bp=("octalesc",)
def dD(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cT(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dF(byte,mode):
 if mode=="minimal":
  return"\\t"+cT(byte)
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
  return"\\t"+dD(byte)
 return"\\t"+dD(byte)
def cf(data,mode):
 return"".join(dF(byte,mode)for byte in data).encode("ascii"
  )
def cU(mode):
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
def b0(m,mode):
 return m.group(1)
def fr(raw,mode):
 hV=mode in bo
 g8=mode in a2
 iF=mode in bg;lP=mode in bp
 if hV:
  dist=[0]*3
 elif g8:
  dist=[0]*10
 elif iF:
  dist=[0]*2
 elif lP:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;mD=0;decimal_digit_count=0
 x_count=0;jn=0;nl=0;pat=cU(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b0(m,mode)
   t_count+=token.count(116);mD+=token.count(92);x_count+=token.count(120)
   if hV:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif g8:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iF:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lP:
    jn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nl+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-mD-decimal_digit_count\
  -x_count-jn-nl
 total_digit_count=ternary_digit_count+decimal_digit_count+jn+nl
 return(t_count,ternary_digit_count,mD,decimal_digit_count,x_count
  ,jn,ent,first,nl,tuple(dist),other,total_digit_count)
def bH(data,mode,line_size,eol):
 raw=cf(data,mode)
 (t_count,ternary_digit_count,mD,decimal_digit_count,x_count,
  jn,ent,first,nl,dist,other,total_digit_count)=fr(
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
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,mD,decimal_digit_count,x_count
  ,jn,ent,first,nV,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nl,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bH(data,alphabet_mode,line_size,eol)
def bv(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cU(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b0(m,mode)
   if mode in eg:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bg:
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
 back=bytes(out);again,_c,_s,_l=bH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hU(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=dE(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,ny,decimal_digit_count,x_count,
  octal_digit_count,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,
  total_digit_count)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*ny,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*l7,"other_body_chars":8*
  q1,"line_crlfs":8*len(eol)*nV,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qk else 8*len(i5),
  "footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=bv(hf,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"ternary",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  ny),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iV),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",l7),("digit_distribution",
  oh),("other_body_chars",q1),("body_chars",kH),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"ternary_text":text,"escape_chars":ji,
  "ternary_data":payload,"ternary_encoded":rI}
b4=("primary","boundary","check","minimal","chrprint")
aV=("primary","boundary","check","minimal",
 "chrprint")
aP=("ternesc",);aO=("descesc","dent")
aT=("binesc",);aW=("octalesc",)
def bU(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bE(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aJ(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bW(byte,mode):
 if mode=="minimal":
  return"\\q"+bE(byte)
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
  return"\\q"+bU(byte)
 return"\\q"+bU(byte)
def bt(data,mode):
 return"".join(bW(byte,mode)for byte in data).encode(
  "ascii")
def bF(mode):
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
def bj(m,mode):
 return m.group(1)
def cQ(raw,mode):
 d0=mode in aV
 hV=mode in aP
 g8=mode in aO
 iF=mode in aT
 lP=mode in aW
 if d0:
  dist=[0]*4
 elif hV:
  dist=[0]*3
 elif g8:
  dist=[0]*10
 elif iF:
  dist=[0]*2
 elif lP:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;mD=0;ternary_digit_count=0
 x_count=0;jn=0;nl=0;pat=bF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bj(m,mode)
   q_count+=token.count(113);mD+=token.count(92);x_count+=token.count(120)
   if d0:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hV:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif g8:
    for c in digits:
     dist[c-48]+=1
   elif iF:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lP:
    jn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nl+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-mD-ternary_digit_count\
  -x_count-jn-nl
 total_digit_count=quaternary_digit_count+ternary_digit_count+jn\
  +nl
 return(q_count,quaternary_digit_count,mD,ternary_digit_count,
  x_count,jn,ent,first,nl,tuple(dist),other,
  total_digit_count)
def bc(data,mode,line_size,eol):
 raw=bt(data,mode)
 (q_count,quaternary_digit_count,mD,ternary_digit_count,x_count,
  jn,ent,first,nl,dist,other,total_digit_count)=cQ(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bW(byte,mode).encode("ascii")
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
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,mD,ternary_digit_count,
  x_count,jn,ent,first,nV,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nl,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bc(data,alphabet_mode,line_size,eol)
def aY(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bF(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bj(m,mode)
   if mode in b4:
    value=int(digits,4)
   elif mode in aP:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aT:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aW:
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
 back=bytes(out);again,_c,_s,_l=bc(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dZ(seq,line_size=64,alphabet_mode="primary",hF
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=bV(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,ny,ternary_digit_count,x_count,
  octal_digit_count,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,
  total_digit_count)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*ny,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*l7,
  "other_body_chars":8*q1,"line_crlfs":8*len(eol)*nV,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qk else 8*
  len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=aY(hf,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"quaternary",data_mode,n,8*len(jb),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  ny),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iV),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",l7),("digit_distribution",
  oh),("other_body_chars",q1),("body_chars",kH),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"quaternary_text":text,"escape_chars":ji,
  "quaternary_data":payload,"quaternary_encoded":rI}
ee=("primary","boundary","check","minimal","chrprint")
bm=("primary","boundary","check","minimal","chrprint")
aQ=("quatesc",);a1=("ternesc",)
a0=("descesc","dent");bf=("binesc",)
bn=("octalesc",)
def dw(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cR(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aK(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aZ(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dy(byte,mode):
 if mode=="minimal":
  return"\\5"+cR(byte)
 if mode=="quatesc":
  return"\\q"+aK(byte)
 if mode=="ternesc":
  return"\\t"+aZ(byte)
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
  return"\\5"+dw(byte)
 return"\\5"+dw(byte)
def cb(data,mode):
 return"".join(dy(byte,mode)for byte in data).encode("ascii"
  )
def cS(mode):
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
def bX(m,mode):
 return m.group(1)
def fk(raw,mode):
 hK=mode in bm
 d0=mode in aQ
 hV=mode in a1
 g8=mode in a0
 iF=mode in bf;lP=mode in bn
 if hK:
  dist=[0]*5
 elif d0:
  dist=[0]*4
 elif hV:
  dist=[0]*3
 elif g8:
  dist=[0]*10
 elif iF:
  dist=[0]*2
 elif lP:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;mD=0
 quaternary_digit_count=0;x_count=0;jn=0;nl=0
 pat=cS(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bX(m,mode)
   if hK:
    five_count+=token.count(53)
   mD+=token.count(92);x_count+=token.count(120)
   if hK:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif d0:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hV:
    for c in digits:
     dist[c-48]+=1
   elif g8:
    for c in digits:
     dist[c-48]+=1
   elif iF:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lP:
    jn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nl+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-mD-quaternary_digit_count\
  -x_count-jn-nl
 total_digit_count=senary_digit_count+quaternary_digit_count+jn+nl
 return(five_count,senary_digit_count,mD,quaternary_digit_count,
  x_count,jn,ent,first,nl,tuple(dist),other,
  total_digit_count)
def bG(data,mode,line_size,eol):
 raw=cb(data,mode)
 (five_count,senary_digit_count,mD,quaternary_digit_count,x_count,
  jn,ent,first,nl,dist,other,total_digit_count)=fk(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dy(byte,mode).encode("ascii")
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
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,mD,quaternary_digit_count,
  x_count,jn,ent,first,nV,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nl,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dx(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bG(data,alphabet_mode,line_size,eol)
def bu(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cS(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bX(m,mode)
   if mode in ee:
    value=int(digits,5)
   elif mode in aQ:
    value=int(digits,4)
   elif mode in a1:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bf:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bn:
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
 back=bytes(out);again,_c,_s,_l=bG(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hJ(seq,line_size=64,alphabet_mode="primary",hF=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=dx(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,ny,quaternary_digit_count,x_count,
  octal_digit_count,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,
  total_digit_count)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*ny,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*l7,
  "other_body_chars":8*q1,"line_crlfs":8*len(eol)*nV,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qk else 8*
  len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=bu(hf,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"quinary",data_mode,n,8*len(jb),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",ny),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iV),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  l7),("digit_distribution",oh),("other_body_chars",
  q1),("body_chars",kH),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"quinary_text":text,"escape_chars":ji,
  "quinary_data":payload,"quinary_encoded":rI}
bO=("primary","boundary","check","minimal","chrprint")
aR=("primary","boundary","check","minimal",
 "chrprint")
aE=("icosaesc",);ae=("enneaesc",)
am=("octaesc",)
af=("heptaesc",)
al=("hexaesc",)
ag=("pentaesc",)
ah=("tetraesc",);av=("triesc",)
at=("duoesc",);az=("unesc",)
aM=("nonesc",);ay=("octesc",)
au=("septesc",);aN=("senesc",)
aF=("quinesc",);an=("quatesc",)
aG=("ternesc",);aD=("descesc","dent")
aL=("binesc",);aS=("octalesc",)
def bA(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def br(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def aA(byte):
 out=[];v=byte
 for _ in range(2):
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
def ar(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def ao(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def ax(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aH(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aw(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def aq(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aI(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aB(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ak(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aC(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bC(byte,mode):
 if mode=="minimal":
  return"\\w"+br(byte)
 if mode=="icosaesc":
  return"\\i"+aA(byte)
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
  return"\\t"+ar(byte)
 if mode=="duoesc":
  return"\\d"+ao(byte)
 if mode=="unesc":
  return"\\u"+ax(byte)
 if mode=="nonesc":
  return"\\9"+aH(byte)
 if mode=="octesc":
  return"\\8"+aw(byte)
 if mode=="septesc":
  return"\\7"+aq(byte)
 if mode=="senesc":
  return"\\6"+aI(byte)
 if mode=="quinesc":
  return"\\5"+aB(byte)
 if mode=="quatesc":
  return"\\q"+ak(byte)
 if mode=="ternesc":
  return"\\t"+aC(byte)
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
  return"\\w"+bA(byte)
 return"\\w"+bA(byte)
def bh(data,mode):
 return"".join(bC(byte,mode)for byte in data).encode(
  "ascii")
def bs(mode):
 if mode=="minimal":
  return re.compile(rb"\\w(0|[1-9ABCDEFGHIJK][0-9ABCDEFGHIJK]{0,1})")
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
 return re.compile(rb"\\w([0-9ABCDEFGHIJK]{2})")
def bb(m,mode):
 return m.group(1)
def b8(raw,mode):
 c8=mode in aR
 hn=mode in aE
 cY=mode in ae
 dW=mode in am
 c4=mode in af
 dU=mode in al
 db=mode in ag
 de=mode in ah
 e1=mode in av
 eN=mode in at
 f9=mode in az
 jm=mode in aM
 fU=mode in ay
 eY=mode in au
 jA=mode in aN
 hK=mode in aF
 d0=mode in an
 hV=mode in aG
 g8=mode in aD
 iF=mode in aL
 lP=mode in aS
 if c8:
  dist=[0]*21
 elif hn:
  dist=[0]*20
 elif cY:
  dist=[0]*19
 elif dW:
  dist=[0]*18
 elif c4:
  dist=[0]*17
 elif dU:
  dist=[0]*16
 elif db:
  dist=[0]*15
 elif de:
  dist=[0]*14
 elif e1:
  dist=[0]*13
 elif eN:
  dist=[0]*12
 elif f9:
  dist=[0]*11
 elif jm:
  dist=[0]*9
 elif fU:
  dist=[0]*8
 elif eY:
  dist=[0]*7
 elif jA:
  dist=[0]*6
 elif hK:
  dist=[0]*5
 elif d0:
  dist=[0]*4
 elif hV:
  dist=[0]*3
 elif g8:
  dist=[0]*10
 elif iF:
  dist=[0]*2
 elif lP:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;w_count=0;icosihenary_digit_count=0;mD=0
 icosary_digit_count=0;x_count=0;jn=0;nl=0
 pat=bs(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bb(m,mode)
   if c8:
    w_count+=token.count(119)
   mD+=token.count(92);x_count+=token.count(120)
   if c8:
    icosihenary_digit_count+=len(digits)
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif hn:
    icosary_digit_count+=len(digits)
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cY:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dW:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif c4:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dU:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif db:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif de:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif e1:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eN:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif f9:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif jm:
    for c in digits:
     dist[c-48]+=1
   elif fU:
    for c in digits:
     dist[c-48]+=1
   elif eY:
    for c in digits:
     dist[c-48]+=1
   elif jA:
    for c in digits:
     dist[c-48]+=1
   elif hK:
    for c in digits:
     dist[c-48]+=1
   elif d0:
    for c in digits:
     dist[c-48]+=1
   elif hV:
    for c in digits:
     dist[c-48]+=1
   elif g8:
    for c in digits:
     dist[c-48]+=1
   elif iF:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lP:
    jn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nl+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-w_count-icosihenary_digit_count-mD-icosary_digit_count\
  -x_count-jn-nl
 total_digit_count=icosihenary_digit_count+icosary_digit_count+jn\
  +nl
 return(w_count,icosihenary_digit_count,mD,icosary_digit_count,
  x_count,jn,ent,first,nl,tuple(dist),other,
  total_digit_count)
def aX(data,mode,line_size,eol):
 raw=bh(data,mode)
 (w_count,icosihenary_digit_count,mD,icosary_digit_count,x_count,
  jn,ent,first,nl,dist,other,total_digit_count)=b8(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bC(byte,mode).encode("ascii")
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
 nV=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(w_count,icosihenary_digit_count,mD,icosary_digit_count,
  x_count,jn,ent,first,nV,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nl,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bB(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aX(data,alphabet_mode,line_size,eol)
def aU(body,mode,line_size,eol,nw):
 if not body:
  return b""if not nw else None
 po=[];pos=0
 for idx,ln in enumerate(nw):
  rw=body[pos:pos+ln]
  if len(rw)!=ln:
   return None
  pos+=ln;po.append(rw)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in po:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(po)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bs(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bb(m,mode)
   if mode in bO:
    value=int(digits,21)
   elif mode in aE:
    value=int(digits,20)
   elif mode in ae:
    value=int(digits,19)
   elif mode in am:
    value=int(digits,18)
   elif mode in af:
    value=int(digits,17)
   elif mode in al:
    value=int(digits,16)
   elif mode in ag:
    value=int(digits,15)
   elif mode in ah:
    value=int(digits,14)
   elif mode in av:
    value=int(digits,13)
   elif mode in at:
    value=int(digits,12)
   elif mode in az:
    value=int(digits,11)
   elif mode in aM:
    value=int(digits,9)
   elif mode in ay:
    value=int(digits,8)
   elif mode in au:
    value=int(digits,7)
   elif mode in aN:
    value=int(digits,6)
   elif mode in aF:
    value=int(digits,5)
   elif mode in an:
    value=int(digits,4)
   elif mode in aG:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aL:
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
 back=bytes(out);again,_c,_s,_l=aX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def c7(seq,line_size=64,alphabet_mode="primary",
 hF="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gy(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mJ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  ol=(data_bits+7)//8;data_bytes=dict_bytes+ol
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(ol*8-data_bits)).to_bytes(ol,"big")if ol else b""
  else:
   sym=bytes(ol)
  payload=dictionary+sym;byte_pad=ol*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jc=(f"-----begin {member_name}-----")
  i5=(f"-----end {member_name}-----")
 else:
  jc=(f"-----BEGIN {member_name}-----")
  i5=(f"-----END {member_name}-----")
 jb=jc.encode()+eol;i4=i5.encode()+eol
 rI,kH,stats,lines=bB(payload,alphabet_mode
  ,line_size,eol)
 (w_count,icosihenary_digit_count,ny,icosary_digit_count,x_count,
  octal_digit_count,ji,iV,nV,j2,
  max_line_len,mean_line_len,l7,oh,q1,
  total_digit_count)=stats
 nT=len(lines)
 qk=container_mode in("no_header_footer","header_footer_excluded")
 k2=b""if qk else jb
 k3=b""if qk else i4;body=rI+(eol if lines else b"")
 text=k2+body+k3
 split={"header":0 if qk else 8*len(jc),"header_crlf":0 if
  qk else 8*len(eol),"w_chars":8*w_count,"icosihenary_digit_chars":
  8*icosihenary_digit_count,"backslash_chars":8*ny,
  "icosary_digit_chars":8*icosary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*l7,
  "other_body_chars":8*q1,"line_crlfs":8*len(eol)*nV,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qk else 8*
  len(i5),"footer_crlf":0 if qk else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hH=data_bits;ja=total-hH;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qk:
   if not raw.startswith(jb):
    ok=False
   raw=raw[len(jb):]
   if not raw.endswith(i4):
    ok=False
   raw=raw[:len(raw)-len(i4)]if i4 else raw
  hf=raw
  if hf!=body:
   ok=False
  hG=aU(hf,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hG is None:
   ok=False;hG=b""
  kQ=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hG)!=kQ:
   ok=False
  if alphabet_mode=="check":
   if len(hG)<4:
    ok=False;hG=b""
   else:
    body,chk=(hG[:-4],hG[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hG=body
  if hG!=payload:
   ok=False
  if len(hG)!=data_bytes:
   ok=False
  fork=hG
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kG=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kG+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kG))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+ja/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+ja\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nY=((0,n,"icosihenary",data_mode,n,8*len(jb),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jc,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nT,len(jb),kH,nV,byte_pad,len
  (text),kH,nT,ji,len(i4),len(
  i4),len(text),line_size,data_mode,len(jb),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jc.encode()),tuple(i5.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jb)),("data_bytes",data_bytes),("lines",
  nT),("encoded_chars",kH),("line_breaks",nV),(
  "escape_count",ji),("text_bytes",len(text)),("w_count",w_count
  ),("icosihenary_digit_count",icosihenary_digit_count),(
  "backslase_count",ny),("icosary_digit_count",icosary_digit_count
  ),("x_count",x_count),("octal_digit_count",octal_digit_count),(
  "first_escape_pos",iV),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",l7),(
  "digit_distribution",oh),("other_body_chars",q1),(
  "body_chars",kH),("total_digit_count",total_digit_count))
 return{"total":total,"header":ja,"preamble":ja,
  "payload":hH,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nY,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nV,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":ja,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nV,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nV,"archive_pad_bytes":nV,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nT,kH,nV,kH),
  "trailer_hex":(tuple(i4),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jb),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jb),"main_block":len
  (jb),"file_block":len(jb),"archive_block_bytes":len(
  jb)+len(i4),"dir_offset":len(jb),
  "dir_length":nT,"offsets":(len(jb),),"header_bytes":
  jb,"icosihenary_text":text,"escape_chars":ji,
  "icosihenary_data":payload,"icosihenary_encoded":rI}
def bN(ids):
 key=tuple(ids)
 if key in ed:
  return ed[key]
 result=ap(list(ids));ed[key]=result
 return result
def ap(ids):
 freq=i6(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dc(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=c7(ids)
 fM=float(c7(ids,alphabet_mode="icosaesc")[
  "total"])
 cq=float(c7(ids,alphabet_mode="enneaesc")[
  "total"])
 da=float(c7(ids,alphabet_mode="octaesc")[
  "total"])
 cy=float(c7(ids,alphabet_mode="heptaesc")[
  "total"])
 c5=float(c7(ids,alphabet_mode="hexaesc")[
  "total"])
 cB=float(c7(ids,alphabet_mode="pentaesc")[
  "total"])
 cD=float(c7(ids,alphabet_mode="tetraesc")[
  "total"])
 d5=float(c7(ids,alphabet_mode="triesc")[
  "total"])
 dO=float(c7(ids,alphabet_mode="duoesc")[
  "total"])
 e5=float(c7(ids,alphabet_mode="unesc")["total"
  ])
 hB=float(c7(ids,alphabet_mode="nonesc")["total"]
  )
 eS=float(c7(ids,alphabet_mode="octesc")[
  "total"])
 d4=float(c7(ids,alphabet_mode="septesc")[
  "total"])
 hM=float(c7(ids,alphabet_mode="senesc")["total"]
  )
 fX=float(hJ(ids)["total"])
 dd=float(dZ(ids)["total"])
 f5=float(hU(ids)["total"])
 fx=float(g7(ids)["total"])
 gW=float(iE(ids)["total"])
 nm=float(pO(ids)["total"]);jo=float(lO(ids)["total"])
 jF=float(l0(ids)["total"])
 jt=float(lV(ids)["total"]);pT=float(rW(ids)["total"])
 mT=float(pt(ids)["total"]);lc=float(nk(ids)["total"])
 ma=float(ot(ids)["total"]);me=float(ov(ids)["total"])
 lT=float(n1(ids)["total"]);nX=float(qy(ids)["total"])
 qC=float(sr(ids)["total"]);gT=float(iB(ids)["total"])
 oB=float(rb(ids)["total"])
 gO=float(iw(ids)["total"])
 gQ=float(iy(ids)["total"])
 gP=float(ix(ids)["total"])
 gS=float(iA(ids)["total"])
 gM=float(iu(ids)["total"])
 gN=float(iv(ids)["total"])
 gR=float(iz(ids)["total"])
 mj=float(oA(ids)["total"]);oz=float(q9(ids)["total"])
 ow=float(q6(ids)["total"]);no=float(pQ(ids)["total"])
 nn=float(pP(ids)["total"]);ni=float(pM(ids)["total"])
 ox=float(q7(ids)["total"]);nW=float(qx(ids)["total"])
 oG=float(rf(ids)["total"]);mB=float(pa(ids)["total"])
 nu=float(pZ(ids)["total"]);mC=float(pb(ids)["total"])
 mI=float(pk(ids)["total"]);n5=float(qD(ids)["total"])
 o9=float(rn(ids)["total"]);kF=float(mS(ids)["total"])
 oo=float(q0(ids)["total"])
 hN=float(jD(ids)["total"])
 oE=float(rc(ids)["total"]);mk=float(oF(ids)["total"])
 k5=float(nj(ids)["total"]);ra=float(sZ(ids)["total"])
 iK=float(kp(ids)["total"]);nK=float(qd(ids)["total"])
 eF=float(ft(ids,0.5)[0])if n else 0.0
 jk=float(ly(ids)["total"])
 lz=float(nI(ids)["total"]);lw=float(nF(ids)["total"])
 nE=float(p9(ids)["total"]);lx=float(nG(ids)["total"])
 nH=float(qb(ids)["total"])
 hQ=float(jI(ids)["total"])
 nD=float(p6(ids)["total"]);mm=float(oH(ids)["total"])
 gY=float(iJ(ids)["total"])
 fy=float(g9(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rG=kK(ids)
 pm_c=sm(ids);gol=i8(ids);rans_c=n4(ids);tans_c=on(ids)
 nt,_,_=hm(freq)
 ld=float(sum(f*nt[x]for x,f in freq.items()))
 f2=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 rX=n*h_bits;_,p8=r1(ids);bwt=pj(ids);ppm=qA(ids)
 ctw=pu(ids);rep=eW(ids);dmc=pA(ids)
 lA=float(nJ(ids)["total"])
 hD=[("icosihenary",b_lz),("icosary",fM),(
  "enneadecary",cq),("octodecary",da),(
  "heptadecary",cy),("hexadecary",c5),(
  "pentadecary",cB),("tetradecary",cD),(
  "tridecary",d5),("duodecary",dO),("undecary",
  e5),("nonary",hB),("octonary",eS),(
  "septenary",d4),("senary",hM),("quinary",
  fX),("quaternary",dd),("ternary",f5
  ),("decimal",fx),("binary",gW),("hex",nm),(
  "octal",jo),("shell",jF),("regex",jt),("js",
  pT),("css",mT),("hent",lc),("uesc",ma),(
  "utf7",me),("puny",lT),("pct",nX),("qp",qC
  ),("base91",gT),("z85",oB),("base45",gO),(
  "base62",gQ),("base58",gP),("base85",gS),
  ("base16",gM),("base32",gN),("base64",gR)
  ,("yenc",mj),("xxe",oz),("uue",ow),("hqx",
  no),("hog",nn),("grp",ni),("wad",ox),("pak"
  ,nW),("zoo",oG),("arc",mB),("lha",nu),(
  "arj",mC),("cab",mI),("rar",n5),("ar",o9),(
  "cpio",kF),("tar",oo),("7z",hN),("zip",
  oE),("zlib",mk),("gzip",k5),("xz",ra),(
  "bzip2",iK),("lzx",nK),("lznt1",jk),("lzrw",
  lz),("lzjb",lw),("lzf",nE),("lzma",lx),(
  "lzo",nH),("snappy",hQ),("lz4",nD),("zstd",
  mm),("brotli",gY),("deflate",fy),("lzss",
  lA),("lzw",float(qc(ids)["total"])),("lz77",lA),(
  "adaptive_huffman",float(fu(ids))),("elias_delta",float(
  rG["totals"]["delta"])),("elias_gamma",float(rG["totals"][
  "gamma"])),("elias_omega",float(rG["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",ld),("shannon_length",f2),("fixed_length",
  float(n*mJ(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",rX),("arithmetic_terminated",rX+2 if n
  else 0.0),("adaptive_arithmetic",eF),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",p8)]
 iN=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hD)
 elems=core["elements"];counts=core["counts"];nA=counts.get("literal",0)
 rep_n=0;kR=0;sM=nA;hv=core["archive_blocks"]
 e3=core["extra_n"];rt=core["chunks"]
 def oj(vals):
  return(r12(sb(vals)),r12(nP(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sn(vals)))
 def mX(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kA(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];p2=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 rZ=sorted(p2,key=lambda r:(-r[1],repr(r[0])))[:10]
 lr=sorted(p2,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mJ(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 l4=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "w_chars",split["w_chars"]),("icosihenary_digit_chars",split[
  "icosihenary_digit_chars"]),("backslash_chars",split["backslash_chars"]
  ),("icosary_digit_chars",split["icosary_digit_chars"]),("x_chars",split
  ["x_chars"]),("octal_digit_chars",split["octal_digit_chars"]),(
  "hex_digit_chars",split["hex_digit_chars"]),("other_body_chars",split[
  "other_body_chars"]),("line_crlfs",split["line_crlfs"]),("final_crlf",
  split["final_crlf"]),("footer",split["footer"]),("footer_crlf",split[
  "footer_crlf"]),))
 sF=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];iL=[e[6]for e in elems]
 fW=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-rX),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),sM,nA,rep_n,kR,rt,
  hv,e3,n,r12(ratio(sM,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kR,sM)),oj(ml_vals),oj(of_vals)
  ,oj(iL),mX(ml_vals),mX(of_vals),mX
  (core["rep_slots"]),mX([e[2]for e in elems]),l4,(core[
  "wlit"],core["chunk_size"],core["window"]),(rt,hv,
  e3),(sM,rt,n),tuple(rZ),tuple(lr),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sF,kA((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kA((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rt,rt),("header_block",hv,rt),(
  "extra_block",e3,rt),("token",sM,sM),(
  "literal",nA,sM),("rep_match",rep_n,sM),(
  "explicit_match",kR,sM),("match",rep_n+kR,sM)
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
 jL=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jq,prev=[],None
 for k in ks:
  pc=c7(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rC=(0.0,)*6
  else:
   rC=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jq.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rC);prev=vals
 cz=(fW,iN,jL,tuple(
  jq))
 primary=per_token
 def jM(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=c7(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kq(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 hW=[jM("line_76",line_size=76),jM("line_72",
  line_size=72),jM("no_wrapping",line_size=0),jM(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jM
  ("minimal_icosihenary",alphabet_mode="minimal"),jM(
  "icosary_escape",alphabet_mode="icosaesc"),jM(
  "enneadecary_escape",alphabet_mode="enneaesc"),jM(
  "octodecary_escape",alphabet_mode="octaesc"),jM(
  "heptadecary_escape",alphabet_mode="heptaesc"),jM(
  "hexadecary_escape",alphabet_mode="hexaesc"),jM(
  "pentadecary_escape",alphabet_mode="pentaesc"),jM(
  "tetradecary_escape",alphabet_mode="tetraesc"),jM(
  "tridecary_escape",alphabet_mode="triesc"),jM(
  "duodecary_escape",alphabet_mode="duoesc"),jM(
  "undecary_escape",alphabet_mode="unesc"),jM("nonary_escape",
  alphabet_mode="nonesc"),jM("octonary_escape",alphabet_mode=
  "octesc"),jM("septenary_escape",alphabet_mode="septesc"),
  jM("senary_escape",alphabet_mode="senesc"),jM(
  "quinary_escape",alphabet_mode="quinesc"),jM(
  "quaternary_escape",alphabet_mode="quatesc"),jM(
  "ternary_escape",alphabet_mode="ternesc"),jM("decimal_escape",
  alphabet_mode="descesc"),jM("decimal_entity",alphabet_mode=
  "dent"),jM("binary_escape",alphabet_mode="binesc"),jM
  ("hex_escape",alphabet_mode="hexesc"),jM("octal_escape",
  alphabet_mode="octalesc"),jM("shell_escape",alphabet_mode=
  "shellesc"),jM("regex_escape",alphabet_mode="regexesc"),
  jM("js_escape",alphabet_mode="jsesc"),jM("css_escape"
  ,alphabet_mode="cssesc"),jM("html_entity",alphabet_mode="hent"
  ),jM("chr_printable",alphabet_mode="chrprint"),jM(
  "checksum_double_sha256",alphabet_mode="check"),jM("lf",
  line_mode="lf"),jM("longer_label",label_mode="longer"),
  jM("no_header_footer",container_mode="no_header_footer"),
  jM("header_footer_excluded",container_mode=
  "header_footer_excluded"),jM("crlfs_excluded",container_mode=
  "crlfs_excluded"),jM("container_excluded",container_mode=
  "data_only"),jM("data_8bit",data_mode="byte8"),jM(
  "data_utf8_newline",data_mode="utf8"),jM("data_dictionary",
  data_mode="dictionary"),jM("reversed",list(reversed(ids))),
  jM("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jM("hapax_removed",[x for x in ids if x not in hapax]),
  jM("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  hW.append(jM(f"cap_{cap_k}_overflow",kq(
   cap_k)))
 half=n//2
 si=[jM("first_half",ids[:half]),jM("second_half",
  ids[half:]),jM("even_positions",ids[1::2]),jM(
  "odd_positions",ids[0::2])]
 if hapax:
  m0=gy(hapax)[0];pB=[x for x in ids if x!=m0]
 else:
  pB=list(ids)
 rE=[]
 for x in ids:
  rE.append(x)
  if x in hapax:
   rE.append(x)
 jB=[jM("drop_one_hapax_type",pB),jM(
  "duplicate_hapax",rE)]
 variants=(tuple(hW),tuple(si),tuple(jB))
 sgt=sH(freq)if n else{"h":0.0,"p0":0.0}
 qT=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=lX(freq)[0];katz_h=ho(freq)[0];jm_h=kN(jm_qs(freqs))
 kn_h,mkn_h,_=lk(freq);wb_h,oy,_=mg(freq)
 rK,qL,sd_b=dJ(ids);huff_l=ratio(ld,n)
 od=ratio(f2,n);rN=float(mJ(v))if v>1 else 0.0
 io=(ft(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(p8,n)
 lz_c=len(lv(ids)["phrases"]);r4=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 so=ratio(sum(ppm["escape_counts"].values()),n)
 rK=[("icosihenary",ratio(b_lz,n)*ln2),("icosary",ratio(
  fM,n)*ln2),("enneadecary",ratio(cq,n)*ln2),(
  "octodecary",ratio(da,n)*ln2),("heptadecary",ratio(
  cy,n)*ln2),("hexadecary",ratio(c5,n)*ln2),
  ("pentadecary",ratio(cB,n)*ln2),("tetradecary",ratio(
  cD,n)*ln2),("tridecary",ratio(d5,n)*ln2),(
  "duodecary",ratio(dO,n)*ln2),("undecary",ratio(
  e5,n)*ln2),("nonary",ratio(hB,n)*ln2),("octonary"
  ,ratio(eS,n)*ln2),("septenary",ratio(d4,n)*ln2
  ),("senary",ratio(hM,n)*ln2),("quinary",ratio(fX,n
  )*ln2),("quaternary",ratio(dd,n)*ln2),("ternary",ratio(
  f5,n)*ln2),("decimal",ratio(fx,n)*ln2),("binary",
  ratio(gW,n)*ln2),("hex",ratio(nm,n)*ln2),("octal",
  ratio(jo,n)*ln2),("shell",ratio(jF,n)*ln2),("regex",
  ratio(jt,n)*ln2),("js",ratio(pT,n)*ln2),("css",ratio(
  mT,n)*ln2),("hent",ratio(lc,n)*ln2),("uesc",ratio(
  ma,n)*ln2),("utf7",ratio(me,n)*ln2),("puny",ratio(
  lT,n)*ln2),("pct",ratio(nX,n)*ln2),("qp",ratio(qC,
  n)*ln2),("base91",ratio(gT,n)*ln2),("z85",ratio(oB,n)*
  ln2),("base45",ratio(gO,n)*ln2),("base62",ratio(gQ,
  n)*ln2),("base58",ratio(gP,n)*ln2),("base85",ratio(
  gS,n)*ln2),("base16",ratio(gM,n)*ln2),("base32",
  ratio(gN,n)*ln2),("base64",ratio(gR,n)*ln2),("yenc"
  ,ratio(mj,n)*ln2),("xxe",ratio(oz,n)*ln2),("uue",ratio(
  ow,n)*ln2),("hqx",ratio(no,n)*ln2),("hog",ratio(nn
  ,n)*ln2),("grp",ratio(ni,n)*ln2),("wad",ratio(ox,n)*ln2),
  ("pak",ratio(nW,n)*ln2),("zoo",ratio(oG,n)*ln2),("arc",
  ratio(mB,n)*ln2),("lha",ratio(nu,n)*ln2),("arj",ratio(
  mC,n)*ln2),("cab",ratio(mI,n)*ln2),("rar",ratio(n5
  ,n)*ln2),("ar",ratio(o9,n)*ln2),("cpio",ratio(kF,n)*ln2),
  ("tar",ratio(oo,n)*ln2),("7z",ratio(hN,n)*ln2),("zip",
  ratio(oE,n)*ln2),("zlib",ratio(mk,n)*ln2),("gzip",ratio(
  k5,n)*ln2),("xz",ratio(ra,n)*ln2),("bzip2",ratio(
  iK,n)*ln2),("lzx",ratio(nK,n)*ln2),("lznt1",ratio(
  jk,n)*ln2),("lzrw",ratio(lz,n)*ln2),("lzjb",ratio(
  lw,n)*ln2),("lzf",ratio(nE,n)*ln2),("lzma",ratio(
  lx,n)*ln2),("lzo",ratio(nH,n)*ln2),("snappy",ratio(
  hQ,n)*ln2),("lz4",ratio(nD,n)*ln2),("zstd",ratio(
  mm,n)*ln2),("brotli",ratio(gY,n)*ln2),("deflate",
  ratio(fy,n)*ln2),("lzss",ratio(lA,n)*ln2),("lzw",
  ratio(qc(ids)["total"],n)*ln2),("lz77",ratio(lA,n)*ln2),(
  "adaptive_huffman",ratio(fu(ids),n)*ln2),("elias_delta",
  ratio(rG["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rG[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rG["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",so),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",r4),(
  "huffman",huff_l*ln2),("shannon_length",od*ln2),("fixed_length",
  rN*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(rX+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  io*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qT),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  oy),("perks",ha(freqs,ratio(1,v))[0]),("laplace",
  ha(freqs,1.0)[0]),("jeffreys",ha(freqs,0.5)[0]),(
  "wolpert_wolf",ha(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sg(freqs)["primary"])]+rK
 lU={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sG=sd_b/ln2;entropy_comp=[]
 for label,val in rK:
  val_b=val if label in lU else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sG)),r12(ratio(val_b-per_token,sG))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qL]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pv=mU=rz=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pv+=ratio(count,v)
  mU+=ratio(k*count,n)
  ng=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rz+=ng
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  p7=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=p7
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pv),r12(mU),r12(ng),r12(rz),r12(p7),r12
   (cum_lz),r12(sb([occ_lengths[i]for i in idx])),r12(sb([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rz+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sb([occ_lengths[i
  ]for i in gt_idx])),r12(sb([first_pos[x]for x in gt]))))
 mR=(h_bits,per_token)
 hc=gy(x for x,f in freq.items()if f>=3);per_id=[]
 su,ss={},{}
 for ident in hc:
  f=freq[ident];p=ratio(f,n);ob= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sj=list(ids);sj.remove(ident)
  q4=[x for x in ids if x!=ident]
  def leave(seq):
   qR=i6(seq)
   hb=(dc(qR)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(c7(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mR):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qp=leave(sj);typ,q3=leave(q4)
  su[ident]=q3[1]-mR[1];ss[ident]=qp[1]-mR[1]
  kj=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(ob),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kj),r12(ratio(kj,b_lz)))+occ+typ)
 if hc:
  mE=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  ro=[gy(x for x in hc if test(su[x]))for
   test in mE]
  m5=sorted(hc,key=lambda x:(-freq[x],repr(x)))
  pC=sorted(hc,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(su[x]),r12(ss[x])
    )
  eligible=(len(hc),stats4([su[x]for x in hc]),
   stats4([ss[x]for x in hc]),[(len(bd),bd)for bd in
   ro],[entry(x)for x in m5[:10]],[entry(x)for x in pC[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nP(vals)),r12(sn(vals))]
  bands={"above_mean":gy(x for x,f in freq.items()if f*v>n),
   "at_mean":gy(x for x,f in freq.items()if f*v==n),
   "below_mean":gy(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"icosihenary":cz,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def l9(ids):
 freq=i6(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def mY():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def iR():
 out=[]
 for text in mY():
  out+=re.findall(r"analyze_results identifier-icosihenary-escape",text,
   flags=re.IGNORECASE)
 return out
def dN():
 return sum(len(re.findall(r"identifier-icosihenary-escape",t,flags=re.
  IGNORECASE))for t in mY())
def test_analyze_results_identifier_icosihenary_escape_total():
 ids=cA();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_icosihenary_escape_maximum():
 ids=cA()
 assert max(i6(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gL(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_icosihenary_escape_minimum():
 ids=cA()
 assert min(i6(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gL(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_icosihenary_escape_plugin():
 sq=bN(cA())
 assert sq["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_icosihenary_escape_primary():
 sq=bN(cA())
 assert sq["icosihenary"]==EXPECTED_ICOSIHENARY
 assert sq["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_ICOSIHENARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","w_chars",
  "icosihenary_digit_chars","backslash_chars","icosary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==21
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_ICOSIHENARY[1])==100
 assert EXPECTED_ICOSIHENARY[1][0][0]=="icosihenary"
 assert EXPECTED_ICOSIHENARY[1][1][0]=="icosary"
 assert EXPECTED_ICOSIHENARY[1][2][0]=="enneadecary"
 assert EXPECTED_ICOSIHENARY[1][3][0]=="octodecary"
 assert EXPECTED_ICOSIHENARY[1][4][0]=="heptadecary"
 assert EXPECTED_ICOSIHENARY[1][5][0]=="hexadecary"
 assert EXPECTED_ICOSIHENARY[1][6][0]=="pentadecary"
 assert EXPECTED_ICOSIHENARY[1][7][0]=="tetradecary"
 assert EXPECTED_ICOSIHENARY[1][8][0]=="tridecary"
 assert EXPECTED_ICOSIHENARY[1][9][0]=="duodecary"
 assert EXPECTED_ICOSIHENARY[1][10][0]=="undecary"
 assert EXPECTED_ICOSIHENARY[1][11][0]=="nonary"
 assert EXPECTED_ICOSIHENARY[1][12][0]=="octonary"
 assert EXPECTED_ICOSIHENARY[1][13][0]=="septenary"
 assert EXPECTED_ICOSIHENARY[1][14][0]=="senary"
 assert EXPECTED_ICOSIHENARY[1][15][0]=="quinary"
 assert EXPECTED_ICOSIHENARY[1][16][0]=="quaternary"
 assert EXPECTED_ICOSIHENARY[1][17][0]=="ternary"
 assert EXPECTED_ICOSIHENARY[1][18][0]=="decimal"
 assert EXPECTED_ICOSIHENARY[1][19][0]=="binary"
 assert EXPECTED_ICOSIHENARY[1][20][0]=="hex"
 assert EXPECTED_ICOSIHENARY[1][21][0]=="octal"
 assert EXPECTED_ICOSIHENARY[1][22][0]=="shell"
 assert EXPECTED_ICOSIHENARY[1][23][0]=="regex"
 assert EXPECTED_ICOSIHENARY[1][24][0]=="js"
 assert EXPECTED_ICOSIHENARY[1][25][0]=="css"
 assert EXPECTED_ICOSIHENARY[1][26][0]=="hent"
 assert EXPECTED_ICOSIHENARY[1][27][0]=="uesc"
 assert EXPECTED_ICOSIHENARY[1][28][0]=="utf7"
 assert EXPECTED_ICOSIHENARY[1][29][0]=="puny"
 assert EXPECTED_ICOSIHENARY[1][30][0]=="pct"
 assert EXPECTED_ICOSIHENARY[1][31][0]=="qp"
 assert EXPECTED_ICOSIHENARY[1][32][0]=="base91"
 assert EXPECTED_ICOSIHENARY[1][33][0]=="z85"
 assert EXPECTED_ICOSIHENARY[1][34][0]=="base45"
 assert EXPECTED_ICOSIHENARY[1][35][0]=="base62"
 assert EXPECTED_ICOSIHENARY[1][36][0]=="base58"
 assert EXPECTED_ICOSIHENARY[1][37][0]=="base85"
 assert EXPECTED_ICOSIHENARY[1][38][0]=="base16"
 assert EXPECTED_ICOSIHENARY[1][39][0]=="base32"
 assert EXPECTED_ICOSIHENARY[1][40][0]=="base64"
 assert EXPECTED_ICOSIHENARY[1][41][0]=="yenc"
 assert EXPECTED_ICOSIHENARY[1][42][0]=="xxe"
 assert EXPECTED_ICOSIHENARY[1][43][0]=="uue"
 assert EXPECTED_ICOSIHENARY[1][44][0]=="hqx"
 assert EXPECTED_ICOSIHENARY[1][45][0]=="hog"
 assert EXPECTED_ICOSIHENARY[1][46][0]=="grp"
 assert EXPECTED_ICOSIHENARY[1][47][0]=="wad"
 assert EXPECTED_ICOSIHENARY[1][48][0]=="pak"
 assert EXPECTED_ICOSIHENARY[1][49][0]=="zoo"
 assert EXPECTED_ICOSIHENARY[1][50][0]=="arc"
 assert EXPECTED_ICOSIHENARY[1][51][0]=="lha"
 assert EXPECTED_ICOSIHENARY[1][52][0]=="arj"
 assert EXPECTED_ICOSIHENARY[1][53][0]=="cab"
 assert EXPECTED_ICOSIHENARY[1][54][0]=="rar"
 assert EXPECTED_ICOSIHENARY[1][55][0]=="ar"
 assert EXPECTED_ICOSIHENARY[1][56][0]=="cpio"
 assert EXPECTED_ICOSIHENARY[1][57][0]=="tar"
 assert EXPECTED_ICOSIHENARY[1][58][0]=="7z"
 assert EXPECTED_ICOSIHENARY[1][59][0]=="zip"
 assert EXPECTED_ICOSIHENARY[1][60][0]=="zlib"
 assert EXPECTED_ICOSIHENARY[1][61][0]=="gzip";assert prim[42][22][7][0]=="w_count"
 assert prim[42][22][8][0]=="icosihenary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="icosary_digit_count"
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
 assert EXPECTED_ICOSIHENARY[1][62][0]=="xz"
 for row in EXPECTED_ICOSIHENARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_ICOSIHENARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_icosihenary_escape_prefix():
 rows=EXPECTED_ICOSIHENARY[3];prim=EXPECTED_ICOSIHENARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_icosihenary_escape_variants():
 sq=bN(cA())
 assert sq["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==50
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_icosihenary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icosihenary_escape_comp():
 sq=bN(cA())
 assert sq["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==133
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["icosihenary","icosary"
  ,"enneadecary","octodecary","heptadecary","hexadecary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sq["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sq["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_icosihenary_escape_spectrum():
 sq=bN(cA())
 assert sq["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_icosihenary_escape_eligible():
 sq=bN(cA())
 assert sq["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_icosihenary_escape_elig_ids():
 pe=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pe+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pe)==EXPECTED_ELIGIBLE[0]
 assert len(set(pe))==len(pe);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pe);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icosihenary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pg=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pg==sorted(pg)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_icosihenary_escape_summary():
 sq=bN(cA())
 assert sq["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_icosihenary_escape_bands():
 sq=bN(cA())
 assert sq["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_icosihenary_escape_top_shares():
 ids=cA();assert l9(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_icosihenary_escape_top10():
 freq=i6(cA())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_icosihenary_escape_bottom10():
 freq=i6(cA())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_icosihenary_escape_dist():
 freq=i6(cA())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_icosihenary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rD(1)+gamma)<1e-9
 assert abs(q2(1)-math.pi**2/6)<1e-9;assert eP(5)=="00101"
 assert eL(5)=="01101";assert eT(4)=="101000"
 assert bS(1)==[0];assert bS(2)==[1]
 assert bS(3)==[0,0];assert bS(4)==[1,0]
 assert dG(0)==8
 assert bB(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,
  0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bB(b"\x00","primary",64,b"\r\n")[0]==b"\\w00"
 assert bB(b"Hello","primary",64,b"\r\n")[0]==b"\\w39\\w4H\\w53"b"\\w53\\w56"
 assert bB(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert bB(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\w0\\w1\\wA\\wC3"
 assert bB(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert aU(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aU(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert bB(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert aU(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aU(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert bB(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert aU(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert aU(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bB(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert aU(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aU(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert bB(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert aU(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert aU(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bB(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert aU(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\p121\r\n","pentaesc",64,b"\r\n",[5])is None
 assert bB(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert aU(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aU(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert bB(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aU(b"\\t000\\t168\r\n","triesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aU(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bB(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bB(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bB(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bB(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bB(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bB(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bB(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\w48\\w00"
 assert aU(b"\\w00\r\n","primary",64,b"\r\n",[4])==b"\x00"
 assert aU(b"\\w39\\w4H\r\n","primary",64,b"\r\n",[
  8])==b"He"
 assert aU(b"\\wC3\r\n","primary",64,b"\r\n",[4])==b"\xff"
 assert aU(b"\\w0a\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0b\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0c\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0d\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0e\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0f\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0g\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0h\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0i\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0j\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0k\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\wC4\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\wKK\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\w0L\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert aU(b"w00\r\n","primary",64,b"\r\n",[3])is None
 assert aU(b"\\w0\r\n","primary",64,b"\r\n",[3])is None
 assert aU(b"\\w0\\w1\\wA\\wC3\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert aU(b"\\w00\r\n","minimal",64,b"\r\n",[4])is None
 assert aU(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aU(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert aU(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aU(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aU(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aU(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aU(b"\\8000\\8377\r\n","octesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aU(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aU(b"\\7000\\7513\r\n","septesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aU(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aU(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aU(b"\\t100111\r\n","ternesc",64,b"\r\n",[8
  ])is None
 assert bB(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aU(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bB(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aU(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aU(b"Hi&<>$'\\w48\\w00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert aU(b"\\w00 \r\n","primary",64,b"\r\n",[5])is None
 assert aU(b"\\w00\t\r\n","primary",64,b"\r\n",[5])is None
 assert aU(b"\xff\\n00\r\n","primary",64,b"\r\n",[5
  ])is None
 mK=bB(b"foob","check",64,b"\r\n")
 qE=aU(mK[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in mK[3]])
 assert qE[:4]==b"foob";assert len(qE)==8
 single=c7(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icosihenary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icosihenary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("w_count",single["data_bytes"])
 assert single["fields"][8]==("icosihenary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("icosary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=c7(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=c7(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 p4=c7([f"x{i}"for i in range(70)]);assert p4["chunks"]==1
 assert p4["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"icosaesc"},{"alphabet_mode":"enneaesc"},{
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
  assert c7(seq,**kw)["decode_ok"]is True,kw
 assert hJ(seq)["decode_ok"]is True
 assert dZ(seq)["decode_ok"]is True
 assert hU(seq)["decode_ok"]is True
 assert l0(seq)["decode_ok"]is True
 assert lV(seq)["decode_ok"]is True;assert rW(seq)["decode_ok"]is True
 assert pt(seq)["decode_ok"]is True;assert nk(seq)["decode_ok"]is True
 assert n1(seq)["decode_ok"]is True;assert qy(seq)["decode_ok"]is True
 assert iB(seq)["decode_ok"]is True;assert rb(seq)["decode_ok"]is True
 assert iw(seq)["decode_ok"]is True
 assert iw(seq)["decode_ok"]is True
 assert iy(seq)["decode_ok"]is True;assert q7(seq)["decode_ok"]is True
 assert qx(seq)["decode_ok"]is True;assert pa(seq)["decode_ok"]is True
 assert pb(seq)["decode_ok"]is True;assert pk(seq)["decode_ok"]is True
 assert qD(seq)["decode_ok"]is True;assert rn(seq)["decode_ok"]is True
 assert mS(seq)["decode_ok"]is True
 assert jD(seq)["decode_ok"]is True;assert rc(seq)["decode_ok"]is True
 assert oF(seq)["decode_ok"]is True;assert nj(seq)["decode_ok"]is True
 assert sZ(seq)["decode_ok"]is True;assert kp(seq)["decode_ok"]is True
 assert qd(seq)["decode_ok"]is True;assert ly(seq)["decode_ok"]is True
 assert nF(seq)["decode_ok"]is True;assert p9(seq)["decode_ok"]is True
 assert nG(seq)["decode_ok"]is True;assert qb(seq)["decode_ok"]is True
 assert jI(seq)["decode_ok"]is True;assert p6(seq)["decode_ok"]is True
 assert oH(seq)["decode_ok"]is True
 assert iJ(seq)["decode_ok"]is True
 assert g9(seq)["decode_ok"]is True
 assert nJ(seq)["decode_ok"]is True;assert rm(seq)["decode_ok"]is True
 assert fu(seq)==rm(seq)["total"];empty=bN([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["icosihenary"][3]==()
 qH=bN(["a"]*20);assert qH["eligible"][0]==1
 assert qH["plugin"][0]==0.0;assert qH["primary"]>0.0
 nQ=["a","b","a","c","a","b"];mixed=bN(nQ)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sm(seq)["decode_ok"]is True
 assert i8(seq)["decode_ok"]is True
 assert on(seq)["decode_ok"]is True;assert n4(seq)["decode_ok"]is True
 assert kK(seq)["decode_ok"]is True;assert qc(seq)["decode_ok"]is True
def test_analyze_results_identifier_icosihenary_escape_first_last():
 ids=cA();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert iR()==EXPECTED_DOC_ANCHORS
 assert dN()==EXPECTED_DOC_OCCURRENCES
