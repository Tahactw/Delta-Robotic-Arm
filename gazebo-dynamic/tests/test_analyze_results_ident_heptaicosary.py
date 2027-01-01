"""Static parity contract (#9344): scripts/analyze_results.py identifier-heptaicosary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_heptaicosary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_heptaicosary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HEPTAICOSARY,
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
def cW():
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
def jv(ids):
 return Counter(ids)
def g9(ids,target):
 return sorted(x for x,f in jv(ids).items()if f==target)
def od(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sB(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sN(vals):
 if not vals:
  return 0.0
 mu=sB(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sB(vals)),r12(od(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dB(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def r1(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def rt(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sG(freqs,n=None,v=None,js=None,nZ=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nZ is None:
  nZ=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nZ):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=r1(big_a+1)-sum(((f+a)/big_a)*r1(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sx=rows[0]if rows else None
 for r in rows:
  if sx is None or r["w"]>sx["w"]:
   sx=r
 return{"rows":rows,"primary":primary,"map":sx,"n":n,"v":v}
ir=0.5772156649015328606
def dq(k):
 qc=sum(1/j for j in range(1,k));psi_k= -ir+qc
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 qh=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*qh
def dv(freq):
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
def ea(ids):
 freq=jv(ids);n,v=len(ids),len(freq)
 la=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jU=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in la],[(label,0.0)for label in
   jU],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dB(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sK=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dq(f))for f in freq.
  values())
 pP=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pP*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qv=0.0
  for ident,f in freq.items():
   sV=dict(freq);sV[ident]-=1;qv+=(f/n)*dB(sV)
  nQ=n*h-(n-1)*qv
 else:
  nQ=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sb=[("miller_madow",h+corr),("panzeri_treves",sK),(
  "grassberger",grassberger),("hausser_strimmer",dv(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nQ)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 s3=sum(1 for f in freq.values()if f>10)
 rY=sum(1 for f in freq.values()if 2<=f<=10)
 kS=(s3+rY/theta if theta>0 else float(v))
 if pP>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pP*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pP+v1/pP*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jy=(v/pP if pP>0 else float(v))
 ra=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",kS),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jy),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sb,ra,sd_b
def hB(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=r1(big_a+1)-sum(((f+beta)/big_a)*r1(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gA(freqs,sW):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sW>=1:
  return 0.0
 return-sum((1-sW)*(f/n)*math.log((1-sW)*(f/n))for f in freqs)
def tm(freqs,sW,split):
 base=gA(freqs,sW)
 if sW>0 and split>0:
  return base+sW*math.log(split/sW)
 return base
def mJ(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sW=v1/(n+v1)if n+v1>0 else 0.0
 return(gA(freqs,sW),tm(freqs,sW,v1),sW)
def lc(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def je(ps,qs):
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
def kn_qs(freqs,pW=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pW*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pW,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gh(freq):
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
 _,_,_,_,c1,c2,c3=gh(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lN(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return lc(qs),lc(qms),lam
def hO(freq):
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
def lM(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(lc(jm_qs(freqs)),hO(freq))
def qj(freq,oO=5,pW=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>oO for f in freqs];rZ=n if n_q is None else n_q
 qs=[(f-pW)/rZ if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sW=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  s8=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sW/s8 if s8 else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":lc(qs),"alpha":alpha,"r":sW,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hN(freq):
 raw=qj(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,oO=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>oO for f in freqs];rZ=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rZ if s and rZ else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":lc(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mp(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def fo(freq,kmax=10,rz=False,use_z=True,j5=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qO=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qO):
  q=qO[idx-1]if idx else 0;t=(qO[idx+1]if idx+1<len(qO)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qO if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if j5 is not None:
  b=j5;a=sB([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rz else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sB(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oD(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def s6(freq,kmax=10,rz=False,use_z=True,j5=None,
 sW=None,pW="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=fo(freq,kmax=kmax,rz=
  rz,use_z=use_z,j5=j5)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sW is None else sW
 def p9(k):
  if pW=="none":
   return float(k)
  if pW=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oD(k,b)
 fstars=[p9(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":lc(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def j2(freq):
 raw=s6(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dy(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hL(tn):
 items=sorted(tn.items())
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
def ig(freq):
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
def en(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hL(freq);h_bits=dB(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fR(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def m9(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lT(seq):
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
def sr(seq,mI=None):
 parse=lT(seq);v=(len(set(seq))if mI is None else mI)
 literal=m9(max(v,1))
 bits=sum(m9(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=m9(max(parse["dict_size"],1))
 return parse,float(bits)
def ss(seq):
 n=len(seq);freq=jv(seq)
 h_bits=(dB(freq)/math.log(2)if n else 0.0);parse,bits=sr(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def mw(x):
 return(1,x)if isinstance(x,str)else(0,x)
def j0(seq):
 sent="__sentinel__";sP=set(seq)
 while sent in sP:
  sent+="_"
 return sent
def il(ranks):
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
def cj(ranks):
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
def mb(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def s1(seq):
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
def pI(seq,gp="first",qI=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=mw)
 if gp=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cj([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=j0(seq);ext=seq+[sent]
  if gp=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=il([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=s1(last)
 if qI is not None:
  hY=list(qI)
 elif sent is not None:
  hY=[sent]+alphabet
 else:
  hY=alphabet
 mtf=mb(last,hY)
 h_mtf_bits=b0(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=b0(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 ng=[];idx=primary_index
 for _ in range(m):
  ng.append(last[idx]);idx=lf[idx]
 sU=ng[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sU==ext,}
def qY(seq,oc=2,method="C",mF=True,qG=None):
 seq=list(seq);n=len(seq);ti=len(set(seq))
 tj=(ti if qG is None else qG)
 contexts={o:{}for o in range(oc+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jO=None
  for order in range(oc,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rV=contexts[order].get(ctx)
   if not rV:
    escape_counts[order]+=1
    continue
   total=sum(rV.values());distinct=len(rV);c=rV.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jO=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jO is None:
   jO= -1;prob*=(1/tj if tj>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jO)
  if mF or jO<0:
   top=oc
  else:
   top=jO
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rV=contexts[order].setdefault(ctx,Counter());rV[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def n0(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pS(seq,ob=2,alpha=0.5,prior=0.5,kM=None):
 seq=list(seq);n=len(seq);ti=len(set(seq))
 th=(ti if kM is None else kM);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sF(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(ob,t)+1)]
  for ctx in path:
   sF(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*th)if th>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jV=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if th>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*th))
  nd=None;nc=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==ob:
    new_pw=node["log_pe"]
   else:
    if nd is not None:
     node["sum_child"]+=(nc-nd)
    new_pw=n0(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;nd,nc=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jV;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qL(node,depth,ob=2,prior=0.5):
 if depth==ob:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jS(seq,tie="min_repr",k2="overlap",oO=2,cap=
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
  if k2=="nonoverlap":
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
  if best<oO:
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
def fZ(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fZ(a,rules)+fZ(b,rules)
def fk(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jS(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*m9(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pY(seq,alpha0=0.5,oO=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def oh(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[oh(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  ck=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=oO and(not guard or ck>st["tc"][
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
def ot(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gW(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pj(freq,m,alloc="primary"):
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
def ov(seq,m=None,alloc="primary",e4="asc",sf=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=jv(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if e4=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gW(freq)
 q=pj(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oj=(list(range(n))if sf else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oj:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;r4=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*r4+math.log2(x_final)
 else:
  total_bits=float(8*(r4+flush))
 stack=list(emitted);dstate=x_final;decoded=[];rl=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   rl[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=rl[slot]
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
 p5=list(reversed(seq))if sf else list(seq)
 decode_ok=bool(ok and decoded==p5)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":r4,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":r4-len
  (stack),"decoded":decoded}
def gX(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def oM(seq,table_l=None,alloc="primary",e4="asc",
 sf=False,end_state=None,ij=None,spread=2654435761):
 seq=list(seq);freq=jv(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if e4=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gW(freq)
 q=pj(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gX(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 oj=(list(range(n))if sf else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oj:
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
 initial=cur;r4=sum(nb_by_pos)
 if ij is None:
  ij=r_bits
 total_bits=float(ij+r4)if n else 0.0;stack=list(emitted)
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
 p5=list(reversed(seq))if sf else list(seq)
 decode_ok=bool(ok and decoded==p5 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":r4,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":r4 if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def f8(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def f7(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=f8(m)
 return q+1+(b-1 if rem<cutoff else b)
def el(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=f8(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def gm(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gW(freq)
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
def jx(ids,ou="freq_desc",se=None,unary="zeros_one"):
 ids=list(ids);freq=jv(ids);order=gm(ids,freq,ou)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if se is not None:
  m_star=se
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(f7(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[f7(r,m_star)for r in occ_ranks]
 codewords={x:el(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=f8(m_star);ok=True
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
def eh(v):
 return 2*(v.bit_length()-1)+1
def eg(v):
 fl=v.bit_length()-1
 return eh(fl+1)+fl
def ej(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def f3(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fd(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def e9(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fd(fl+1)+suffix
def fh(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cl(v):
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
def fr(v):
 return"0"*(v-1)+"1"
iq=(("delta",e9,eg),("gamma",
 fd,eh),("omega",fh,ej)
 ,("fibonacci",cl,f3),("unary",fr,
 lambda v:v))
def fD(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fC(bits,pos):
 head,pos=fD(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fE(bits,pos):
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
ev={"delta":fC,"gamma":fD,"omega":
 fE}
def k8(ids,ou="freq_desc",offset=0):
 ids=list(ids);freq=jv(ids);order=gm(ids,freq,ou)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in iq:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=ev[label](bits,pos)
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
def mj(freq,limit=10,nR=False,ro=False,
 fe=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else m9(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gW(freq);rank={x:i for i,x in enumerate(asc)}
 def s9(x):
  return-rank[x]if ro else rank[x]
 ta=[(freq[x],0,s9(x),x)for x in asc]
 ta.sort(key=lambda t:(t[0],t[1],t[2]))
 if fe:
  queue=sorted(ta,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(ta)
 for _level in range(used,1,-1):
  qT=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qT.append((a[0]+b[0],1,len(qT),(a,b)))
  merged=ta+qT
  merged.sort(key=lambda t:(t[0],-t[1]if nR else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sM(ids,limit=10,**kw):
 ids=list(ids);freq=jv(ids)
 lengths,feasible,used=mj(freq,limit,**kw);codewords={}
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
o6="\uffffNYT"
def pg(counts,distinct,md,jC,gc):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gc is not None:
   weight=counts.get(x,0)+(gc or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jC:
  heap.append((md,0,o6,len(distinct),("leaf",o6)))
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
def kn(seq,bitstring,distinct,width,lK,md,
 mo,gc):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  sk=(mo or gc is not None or len(counts)<v)
  root,_paths,rJ=pg(counts,distinct,md,sk,
   gc)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==o6:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(lK):
    return False,pos,len(bitstring)-pos
   symbol=lK[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rL(seq,md=1.0,mo=False,jD="id_asc",
 kb=False,gz=False,gc=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kb:
  width=m9(v+1)
 else:
  width=m9(v)
 if jD=="first":
  lK=[]
  for x in seq:
   if x not in lK:
    lK.append(x)
 else:
  lK=list(distinct)
 qg={x:i for i,x in enumerate(lK)};counts={};rows=[];m5=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jW=x in counts;hw=counts.get(x,0)
  if gz:
   counts[x]=hw+1
  sk=(mo or gc is not None or len(counts)<v)
  _root,paths,rJ=pg(counts,distinct,md,sk,
   gc)
  if jW:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gc is not None or jW or gz:
   code=paths[x]
   if jW:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qN=paths[o6];fixed=format(qg[x],"b").zfill(width)if width else""
   code=qN+fixed;split[0]+=len(qN);split[1]+=width
  if not jW:
   first_bits[x]=len(code)
  cum+=len(code);m5.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jW,hw,code,len(code),cum))
  if not gz:
   counts[x]=hw+1
 bitstring="".join(m5)
 gb=(mo or gc is not None or len(counts)<v)
 _root,final_paths,final_depths=pg(counts,distinct,md,
  gb,gc)
 if gz:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=kn(seq,bitstring,distinct,width,
   lK,md,mo,gc)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fS(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=m9(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;si=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,o6,v,nyt))
  si(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pM=c1 or c2
   if pM:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pM))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def kC(seq,i,window,max_len,overlap,j8):
 n=len(seq);pG,best_d=0,0;sz=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sz if overlap else min(sz,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pG or(j8 and ell==pG and ell>0):
   pG,best_d=ell,d
   if pG==sz and not j8:
    break
 return pG,best_d
def n7(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,j8=False,hP=True,l8=True,gf=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=m9(v)if v>1 else 0;lR=(1 if hP else 0)+width
 nm=m9(window)if window>1 else 0
 ql=m9(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,rI=kC(seq,i+1,window,max_len,overlap,j8
    )
   if p2>=ell+1:
    hD=True
  if hD:
   charge=lR;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if l8 else 0)+nm+ql);cum+=charge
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
def gQ(seq,order):
 freq=jv(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gW(freq)
def lZ(codes,initial,offset=0,cap=None,pK=None,l9=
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
  out.extend(cur);skip=(l9 is not None and len(prev)>=l9)
  if not skip:
   if cap is not None and pK=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pK=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qC(seq,order="sorted",offset=0,cap=None,pK=None,
 l9=None,mK="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gQ(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if l9 is not None and len(w)>=l9:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pK=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pK=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rK,sE in raw:
  if mK=="fixed_final":
   width=m9(max(2,final_size))
  elif mK=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,m9(vv))
  elif mK=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,m9(sE+1))
  else:
   width=max(1,m9(sE))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sE),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sE))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lZ([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pK=pK,l9=l9)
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
 feasible=m<=(1<<limit);mG=limit if feasible else m9(m)
 order={x:i for i,x in enumerate(alphabet)}
 ta=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(ta)
 for _level in range(mG,1,-1):
  qT=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qT.append((a[0]+b[0],1,len(qT),(a,b)))
  queue=sorted(ta+qT,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def kq(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hA(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,j8=False,header_mode="primary",jh=4,qE=15,
 p8=False,lx=False,pL=False,hR=False,
 cN=None):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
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
 if pL:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bS(freq,alphabet,qE)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=kq(lengths,alphabet)
  qt={x:codes[x]for x in ll_alphabet if x in codes}
  k7={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if p8:
   w_ll=m9(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bS(ll_freq,ll_alphabet,qE)
  if lx:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bS(dist_freq,dist_alphabet,qE)
  qt=kq(ll_lengths,ll_alphabet)
  k7=kq(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pL:
  header=3+jh*len(alphabet)
 else:
  lS=(len(ll_alphabet)if cN is None else
   cN)
  header=(3+jh*lS+jh*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kN=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kN.append(qt[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kN.append(qt[("len",ell)])
   kN.append(k7[arg])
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
 kN.append(qt[("eob",)]);bits="".join(kN)
 rev_ll={c:x for x,c in qt.items()}
 q8={c:x for x,c in k7.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in q8),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in q8:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=q8[hit_d]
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
def dJ(seq,pos,f4,mode):
 if mode=="single":
  return 0
 if f4:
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
  if f4:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def b5(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def i7(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,j8=False,hv="primary",oz=4,jh=4
 ,header_mode="primary",qE=15,hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hu=[];sL=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sL.append((start,arg))
  else:
   oG=sL[0][0]if sL else start
   hu.append((oG,list(sL),ell,arg));sL=[]
 if sL:
  hu.append((sL[0][0],list(sL),0,0))
 n_ctx=b5(hv);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};f4=True
 for _start,lits,_ell,_d in hu:
  for pos1,sym in lits:
   ctx=dJ(seq,pos1-1,f4,hv);f4=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bS(lit_freq[c],distinct,64 if qE is
  None else qE)for c in range(n_ctx)]
 nV=[kq(lit_lengths[c],distinct)for c in range(n_ctx)]
 nf=sorted({(len(lits),ell)for _s,lits,ell,_d in hu})
 cmd_alphabet=nf+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hu:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bS(cmd_freq,cmd_alphabet,64 if qE is
  None else qE)
 ne=kq(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(oz)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*oz;explicit=0;hs=[]
 for _s,_lits,ell,d in hu:
  if not ell:
   hs.append(None)
   continue
  if oz and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;hs.append(sym)
  if oz:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oz]
 dist_lengths=bS(dist_freq,dist_alphabet,64 if qE
  is None else qE)
 k7=kq(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jh*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kN=[]
 for idx,(start,lits,ell,d)in enumerate(hu,1):
  pair=(len(lits),ell);rT=cmd_lengths[pair];kN.append(ne[pair])
  qp=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   qp.append(ln);kN.append(nV[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pX=0
  if ell:
   sym_d=hs[idx-1];pX=dist_lengths[sym_d]
   kN.append(k7[sym_d]);k1=start+len(lits)
   for j in range(ell):
    allocated[k1-1+j]+=(rT+pX)/ell
    covered_counts[seq[k1-1+j]]+=1
  charge=rT+sum(qp)+pX;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rT,
   pX,tuple(qp),sum(qp),charge,payload))
  hx=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);hx+=seq[cs-1:cs-1+ell]
  for x in set(hx):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kN.append(ne[("eob",)]);bits="".join(kN)
 sX={c:x for x,c in ne.items()}
 sY=[{c:x for x,c in codes.items()}for codes in nV]
 q8={c:x for x,c in k7.items()}
 sy=max((len(c)for c in sX),default=0)
 sA=[max((len(c)for c in rev),default=0)for rev in sY]
 qF=max((len(c)for c in q8),default=0)
 def q3(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pV=[];cH=True
 while True:
  sym,pos2=q3(sX,pos,sy)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hv=="single":
    ctx=0
   elif cH:
    base=0;ctx=(2*base+(len(decoded)%2)if hv=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hv=="primary":
     ctx=base
    elif hv=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cH=False;lit,pos2=q3(sY[ctx],pos,sA[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=q3(q8,pos,qF)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pV):
     ok=False
     break
    d=pV[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if oz:
    pV=[d]+[x for x in pV if x!=d];pV=pV[:oz]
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
def kt(tn,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 td=sum(tn.get(x,0)for x in alphabet)
 if rest<=0 or td<=0:
  return q
 raw={x:rest*tn.get(x,0)/td for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tn.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def o5(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,j8=False,oz=3,fse_l=4096,hQ="fse",
 jh=4,header_mode="primary",qE=15,hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ri=[];sL=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sL.append((start,arg))
  else:
   oI=sL[0][0]if sL else start
   ri.append((oI,list(sL),ell,arg));sL=[]
 if sL:
  ri.append((sL[0][0],list(sL),0,0))
 gd=[];jG=[]
 for _s,lits,_ell,_d in ri:
  for pos1,sym in lits:
   gd.append(pos1);jG.append(sym)
 lit_n=len(jG);lit_freq=Counter(jG);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kt(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,64 if qE is
   None else qE)
  for pos1,sym in zip(gd,jG):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jw=list(jG);fse_ok=True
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
   x=jG[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gd[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jw=[]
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
   jw.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jw==jG and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in ri})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in ri);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in ri if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in ri if ell);ring=[]
 ring_hits=[0]*oz;explicit=0;repeat_n=0;mr=[]
 for _s,_lits,ell,d in ri:
  if not ell:
   mr.append(None)
   continue
  if oz and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  mr.append(sym)
  if oz:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oz]
 mg={s for s in mr if s}
 of_alphabet=([("R",k+1)for k in range(oz)if("R",k+1)in mg
  ]+sorted((s for s in mg if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in mr if s)
 limit=64 if qE is None else qE
 ll_lengths=bS(ll_freq,ll_alphabet,limit)
 ml_lengths=bS(ml_freq,ml_alphabet,limit)
 of_lengths=bS(of_freq,of_alphabet,limit)
 qt=kq(ll_lengths,ll_alphabet)
 qH=kq(ml_lengths,ml_alphabet)
 qQ=kq(of_lengths,of_alphabet)
 cK=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jh*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cK)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 rg=0;k4=0;kN=[];jn=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(ri,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=mr[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jn
  if ell:
   k1=start+ll
   for j in range(ell):
    allocated[k1-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[k1-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;k4+=charge
  rg+=ll_len+ml_len+of_len;kN.append(qt[ll])
  if ell:
   kN.append(qH[ell]);kN.append(qQ[of_sym])
  kZ=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kZ,lit_nb,ll_len,ml_len,
   of_len,charge,k4))
  hx=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hx+=seq[cs-1:cs-1+ell]
  for x in set(hx):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];rg+=eob_len;kN.append(qt[("eob",)])
 bits="".join(kN);payload=lit_bits+rg
 rev_ll={c:x for x,c in qt.items()};rev_ml={c:x for x,c in qH.items()}
 rev_of={c:x for x,c in qQ.items()}
 def q3(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nX=list(jw);pos=0;ok=fse_ok;pV=[]
 while ok:
  sym,pos2=q3(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nX):
   ok=False
   break
  decoded.extend(nX[:ll]);nX=nX[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=q3(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=q3(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pV):
    ok=False
    break
   d=pV[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if oz:
   pV=[d]+[x for x in pV if x!=d];pV=pV[:oz]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nX and pos==rg==len(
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
def qw(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,j8=False,h0=16,hQ="fixed",mB=
 8,header_mode="primary",hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 width_v=max(1,m9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ri=[];sL=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sL.append((start,arg))
  else:
   oI=sL[0][0]if sL else start
   ri.append((oI,list(sL),ell,arg));sL=[]
 if sL:
  ri.append((sL[0][0],list(sL),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in ri for _p,sym in lits)
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nB(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k4=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(ri,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*nB(ll);ml_ext=8*nB(ell-4)if ell else 0
  qR=h0 if ell else 0
  charge=(mB+ll_ext+ml_ext+qR+lit_bits);k4+=charge
  split["token"]+=mB;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qR;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   k1=start+ll;per=(mB+ll_ext+ml_ext+qR)/ell
   for j in range(ell):
    allocated[k1-1+j]+=per;covered_counts[seq[k1-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mB,lit_bits,ll_ext,ml_ext,
   qR,charge,k4))
  hx=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hx+=seq[cs-1:cs-1+ell]
  for x in set(hx):
   covering_counts[x]+=1
 payload=k4;decoded=[]
 nX=[sym for _s,lits,_e,_d in ri for _p,sym in lits];ok=True
 for _start,lits,ell,d in ri:
  ll=len(lits)
  if ll>len(nX):
   ok=False
   break
  decoded.extend(nX[:ll]);nX=nX[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nX)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def j6(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,j8=False,nh="cheapest",hQ="fixed",
 gj="primary",rp="primary",hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 width_v=max(1,m9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nt=[];sL=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sL.append((start,arg))
  else:
   if sL:
    nt.append((sL[0][0],list(sL),0,0));sL=[]
   nt.append((start,[],ell,arg))
 if sL:
  nt.append((sL[0][0],list(sL),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nt for _p,sym in lits)
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oL(ll):
  if rp=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jc(ell,d):
  if nh=="copy2":
   return 24,"copy_2"
  if nh=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gj!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k4=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(nt,1):
  if lits:
   ll=len(lits);tag=8*oL(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;k4+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    k4))
   hx=[sym for _p,sym in lits]
  else:
   charge,label=jc(ell,d);k4+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,k4))
   hx=seq[start-1:start-1+ell]
  for x in set(hx):
   covering_counts[x]+=1
 payload=k4;decoded=[]
 nX=[sym for _s,lits,_e,_d in nt for _p,sym in lits];ok=True
 for _start,lits,ell,d in nt:
  ll=len(lits)
  if ll>len(nX):
   ok=False
   break
  decoded.extend(nX[:ll]);nX=nX[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nX)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qB(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,j8=False,nh="cheapest",hQ="fixed",
 header_mode="primary",rp="primary",hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 width_v=max(1,m9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nt=[];sL=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sL.append((start,arg))
  else:
   if sL:
    nt.append((sL[0][0],list(sL),0,0));sL=[]
   nt.append((start,[],ell,arg))
 if sL:
  nt.append((sL[0][0],list(sL),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nt for _p,sym in lits)
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oL(ll):
  if rp=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jc(ell,d):
  if nh=="medium":
   return 24,"medium_copy"
  if nh=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lE=0
 if header_mode!="excluded":
  lE=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k4=0
 split={"header":lE//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lE//2}
 for idx,(start,lits,ell,d)in enumerate(nt,1):
  if lits:
   ll=len(lits);tag=8*oL(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;k4+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    k4))
   hx=[sym for _p,sym in lits]
  else:
   charge,label=jc(ell,d);k4+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,k4))
   hx=seq[start-1:start-1+ell]
  for x in set(hx):
   covering_counts[x]+=1
 payload=k4;decoded=[]
 nX=[sym for _s,lits,_e,_d in nt for _p,sym in lits];ok=True
 for _start,lits,ell,d in nt:
  ll=len(lits)
  if ll>len(nX):
   ok=False
   break
  decoded.extend(nX[:ll]);nX=nX[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lE+payload;ok=bool(ok and decoded==seq and not nX)
 return{"total":total,"header":lE,"preamble":lE,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def n4(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,j8=False,q4=4,hQ="fixed",header_mode=
 "primary",hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 width_v=max(1,m9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lD=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k4=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];oy= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;hx=[arg]
  else:
   d=arg;qm=m9(ell)
   if q4>0 and d in ring:
    oy=ring.index(d);charge=4+qm;split["rep_match"]+=charge
   else:
    oy= -1;charge=20+qm;split["explicit_match"]+=charge
   if q4>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[q4:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   hx=seq[start-1:start-1+ell]
  k4+=charge
  elements.append((idx,kind,start,ell,d,oy,charge,k4))
  for x in set(hx):
   covering_counts[x]+=1
 payload=k4;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lD+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lD,"preamble":lD,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qz(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,j8=False,sZ=32,hQ="fixed",header_mode=
 "primary",oO=8,hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 width_v=max(1,m9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hR:
   raw.append(("literal",i));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sZ):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k4=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;h7=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+h7;split["control"]+=8;split["literal_payload"]+=h7
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   hx=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,k4+charge))
  else:
   _k,start,d,ell=item
   if ell<=oO:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hx=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,k4+charge))
  k4+=charge
  for x in set(hx):
   covering_counts[x]+=1
 payload=k4;decoded=[];ok=True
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
def n3(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,j8=False,block=8,hQ="fixed",header_mode=
 "primary",match_charge=16,hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 width_v=max(1,m9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hR:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sl=len(raw)
 blocks=(sl+block-1)//block if sl else 0;full_blocks=sl//block
 partial_items=sl%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();k4=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  i5=block if idx<=full_blocks*block else partial_items
  l7=8.0/i5 if i5 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+l7
   allocated[start]+=charge;hx=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+l7;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hx=seq[start:start+ell]
  k4+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),k4 if k4!=int(k4)else int(
   k4)))
  for x in set(hx):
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
def n6(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,j8=False,block=8,hQ="fixed",header_mode=
 "primary",match_charge=16,hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 width_v=max(1,m9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hR:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kC(seq,i,window,max_len,overlap,j8)
  hD=ell<min_match
  if lazy and not hD and i+1<n:
   p2,_dn=kC(seq,i+1,window,max_len,overlap,j8)
   if p2>=ell+1:
    hD=True
  if hD:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sl=len(raw)
 blocks=(sl+block-1)//block if sl else 0;full_blocks=sl//block
 partial_items=sl%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();k4=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  i5=block if idx<=full_blocks*block else partial_items
  l7=8.0/i5 if i5 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+l7
   allocated[start]+=charge;hx=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+l7;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hx=seq[start:start+ell]
  k4+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),k4 if k4!=int(k4)else int(
   k4)))
  for x in set(hx):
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
def gP(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def lW(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,j8=False,block=8,hQ="fixed",header_mode=
 "primary",match_charge=16,hR=False,cL=None):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 width_v=max(1,m9(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hR:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cL if cL else gP(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=kC(chunk,i,eff_w,cap,overlap,j8);hD=ell<min_match
   if lazy and not hD and i+1<len(chunk):
    lb2=cL if cL else gP(i+1)
    p2,_dn=kC(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,j8)
    if p2>=ell+1:
     hD=True
   if hD:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hQ=="huffman":
  lit_lengths=bS(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 eq=[0]*len(chunks)
 for item in raw:
  eq[item[0]]+=1
 blocks=sum((c+block-1)//block for c in eq)
 full_blocks=sum(c//block for c in eq)
 partial_blocks=sum(1 for c in eq if c%block)
 partial_items=eq[-1]%block if eq else 0;pO=Counter()
 i6=[];lL=[]
 for item in raw:
  ci=item[0];h8=pO[ci];pO[ci]+=1;bi=h8//block
  lL.append((ci,bi))
 i4=Counter(lL);block_starts=[];jX=set()
 for item,key in zip(raw,lL):
  if key not in jX:
   jX.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 k4=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 fj=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  l7=8.0/i4[lL[idx-1]]
  hK=(16.0/eq[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+l7+hK;allocated[start]+=charge
   hx=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+l7+hK
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hx=seq[start:start+ell]
  fj[ci]+=base;k4+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),k4 if k4!=int(k4)else
   int(k4)))
  for x in set(hx):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rO=(eq[ci]+block-1)//block
  fj[ci]+=8*rO+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),eq[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),fj[ci])for ci in range(len(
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
def mU(of,ring,jT):
 if jT and of in ring:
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
 if jT:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qD(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,j8=False,jT=True,hQ=
 "huffman",header_mode="primary",lk=0,hR=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 qg={x:i for i,x in enumerate(distinct)}
 width_v=max(1,m9(v))if v>1 else 1
 kP=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kP):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hR:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qg[block[i]],None
     ))
    i+=1
    continue
   ell,d=kC(block,i,window,max_len,overlap,j8)
   hD=ell<min_match
   if lazy and not hD and i+1<len(block):
    p2,_dn=kC(block,i+1,window,max_len,overlap,j8)
    if p2>=ell+1:
     hD=True
   if hD:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qg[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mU(d,ring,jT);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 ep=[0]*len(kP)
 for item in raw:
  ep[item[0]]+=1
 hV=[];ff=[];block_headers=[]
 for bi in range(len(kP)):
  items=[r for r in raw if r[0]==bi];oa=Counter(r[9]for r in items)
  qn=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hL(oa);ll,_,_=hL(qn)
  hV.append(ml);ff.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   oa)+4*len(qn))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();k4=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fi=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hQ=="fixed":
   n9=width_v
  else:
   n9=hV[bi][sym]
  jE=ff[bi][ls]if ls is not None else 0
  lj=extra+(lk if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=n9;split["length_tree"]+=jE
  split["extra_offset"]+=lj;i0=n9+jE+lj
  element_bases.append(i0)
  hK=(block_headers[bi]/ep[bi]if ep[
   bi]else 0.0)
  charge=i0+hK
  if kind=="literal":
   allocated[start]+=charge;hx=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hx=seq[start:start+ell]
  fi[bi]+=i0;k4+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),k4 if k4!=int(
   k4)else int(k4)))
  for x in set(hx):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kP):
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
     if jT:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jT:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),ep[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fi[bi])for bi in range(len(
  kP)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kP),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hV),"length_distinct":sum(
  len(x)for x in ff),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def b6(s0):
 bits=bin(s0+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kQ(seq,block_size=4096,te=True,tf=True,tg=True
 ,fm=False,group_size=50,header_mode="primary",jq=
 False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq))
 kP=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sC=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hJ=0;k4=0.0;decoded=[];ok=True
 for bi,block in enumerate(kP):
  base=bi*block_size;e6=gW(set(block));sent=j0(block)
  if fm:
   alphabet=[sent]+e6
  else:
   alphabet=e6+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if te:
   ext=block+[sent];order=cj([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   jd=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   jd=[base+j for j in range(len(block))]
  if tf:
   mtf=mb(last,alphabet)
  else:
   mtf=[]
  sC.extend(mtf)
  d9=([ln for val,ln in s1(mtf)if val==0]if tf
   else[])
  zero_runs.extend(d9);coded=[]
  if tf:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tg:
     s0=1
     while j+s0<len(mtf)and mtf[j+s0]==0:
      s0+=1
     cover=tuple(range(j,j+s0))
     for sym in b6(s0):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=s0
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;ja=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;ja=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if jq:
   width=max(1,m9(ja))if ja>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    ja)}
   mz=0
  else:
   lengths=bS(freq,list(range(ja)),20);mz=5
   qZ=lengths[0]
   for sym in range(ja):
    mz+=1+2*abs(lengths[sym]-qZ);qZ=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(ja))
  groups= -(-len(coded)//group_size);hJ+=groups;go=3+15+groups
  jz=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  k0=sum(lengths[sym]for sym,_k,_c in coded)
  qS=(jz+go+mz);block_headers.append(jz)
  block_overheads.append(qS);split["block_header"]+=jz
  split["selector"]+=go;split["table_header"]+=mz
  split["coded"]+=k0
  per_block.append((bi,len(block),a_size,primary_index,len(
   d9),len(coded),groups,qS+k0))
  spread=(qS+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qS/len(coded);k4+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),k4 if k4!=int(k4)else
    int(k4)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oB=set()
   for j in cover:
    pos=jd[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oB.add(seq[pos])
   for x in oB:
    covering_counts[x]+=1
  if tf:
   for j,v in enumerate(mtf):
    if v==0 and jd[j]is not None:
     covered_counts[seq[jd[j]]]+=1
  ta=[sym for sym,_k,_c in coded]
  if jq:
   bitstr="".join(format(sym,"b").zfill(width)for sym in ta)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=kq(lengths,list(range(ja)))
   bitstr="".join(codes[sym]for sym in ta)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=ta or consumed!=k0:
   ok=False
  if tf:
   sD=[];sL=[]
   for sym in got:
    if sym==eob:
     break
    if tg and sym in(0,1):
     sL.append(sym)
     continue
    if sL:
     s0=sum((d+1)*(1<<k)for k,d in enumerate(sL))
     sD.extend([0]*s0);sL=[]
    sD.append(0 if sym==0 else sym-1)
   if sL:
    s0=sum((d+1)*(1<<k)for k,d in enumerate(sL))
    sD.extend([0]*s0)
   lst=list(alphabet);qk=[]
   for idx in sD:
    x=lst[idx];qk.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qk=[alphabet[sym]for sym in got if sym!=eob]
  if te:
   starts={}
   for pos,x in enumerate(sorted(qk,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qk:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   ng=[];idx=primary_index
   for _ in range(len(qk)):
    ng.append(qk[idx]);idx=lf[idx]
   sU=ng[::-1];m6=sU[:-1]
   if sU!=ext:
    ok=False
  else:
   m6=qk
  if m6!=block:
   ok=False
  decoded.extend(m6)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kP),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sC,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hJ,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def d7(value):
 return 8*(-(-max(1,value.bit_length())//7))
def to(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,j8=False,q4=4,do=
 False,cZ=True,kV="choice",container_mode=
 "primary",ge=2):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 wlit=max(1,m9(v))if v else 0
 kX=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;k4=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kX):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=kC(chunk,i,window,max_len,overlap,j8)
   hD=ell<min_match
   if lazy and not hD and i+1<m:
    p2,_dn=kC(chunk,i+1,window,max_len,overlap,j8)
    if p2>=ell+1:
     hD=True
   if hD:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mB=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=ge+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qm=m9(ell)
    if q4>0 and arg in ring:
     slot=ring.index(arg);charge=4+qm;tkind="rep_match"
    else:
     slot= -1;charge=20+qm;tkind="explicit_match"
    if q4>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[q4:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mB+=charge
  props=8 if(cZ or ci==0)else 0;jI=40+props
  hU=mB+32;gx=24;fu=m*wlit
  if kV=="uncompressed":
   choice="uncompressed"
  elif kV=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jI+hU<=gx+
    fu else"uncompressed")
  if do or ci==0:
   reset="dict+state+props"
  elif cZ:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   jz=jI;h7=hU
  else:
   jz=gx;h7=fu;reset="uncompressed"
  chunk_headers+=jz;chunk_payloads+=h7
  s4=(gx+fu-jz-h7)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jz,h7,s4))
  counts[choice+"_chunk"]+=1;spread=jz/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   k9=32/m
   for t in range(m):
    allocated[base+t]+=k9
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;k4+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,k4))
    element_bases.append(charge);hx=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(hx):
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
   k4+=h7
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    h7,k4))
   element_bases.append(h7)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kT=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kT)//8
  )
 varints=(d7(1),d7(unpadded),d7(n)
  )
 nP=8+sum(varints);lJ=nP+(-nP)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kT,"index":lJ,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kX),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eA=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dG=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dF=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
c5=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dc(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(eA)-1):
  if eA[idx]<=ml<eA[idx+1]:
   return(257+idx,eA[idx],dG[idx])
 return 285,258,0
def ct(of):
 of=min(max(of,1),32768)
 for idx in range(len(dF)-1):
  if dF[idx]<=of<dF[idx+1]:
   return(idx,dF[idx],c5[idx])
 return(29,dF[29],c5[29])
def mS(lengths):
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
def nI(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j8=False,kO="dynamic",container_mode="primary",
 jK=None,cM=0):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 wlit=max(1,m9(v))if v else 0
 if jK:
  chunks=[seq[i:i+jK]for i in range(0,n,jK)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 k4=0;decoded=[];ok=True;p7=tuple(0 for _ in range(286))
 lu=tuple(0 for _ in range(30));p6=tuple(0 for _ in range(19))
 nD=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jK if jK else 0);m=len(chunk)
  e8=gW(set(chunk))
  sym_of={x:i for i,x in enumerate(e8)};raw=[]
  if kO=="stored":
   raw=[]
  elif kO=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kC(chunk,i,window,max_len,overlap,j8);emit=ell<min_match
    if lazy and not emit and i+1<m:
     p2,_dn=kC(chunk,i+1,window,max_len,overlap,j8
      )
     if p2>=ell+1:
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
    ll_freq[dc(ell)[0]]+=1;dist_freq[ct(arg)[0]]+=1
  if kO!="stored":
   ll_freq[256]+=1
  if kO in("dynamic","static"):
   hS=bS(ll_freq,list(range(286)),15)
   fa=bS(dist_freq,list(range(30)),15)
  elif kO=="fixed":
   hS={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fa={x:5 for x in range(30)}
  else:
   hS={x:0 for x in range(286)};fa={x:0 for x in range(30)}
  sq=[hS[x]for x in range(286)]
  nn=[fa[x]for x in range(30)]
  if kO in("dynamic","static"):
   rle=mS(sq+nn);rS=Counter(sym for sym,_t,_e in rle)
   hr=bS(rS,list(range(19)),7)
   table=sum(hr[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kO=="fixed":
   rle=[];hr={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hr={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   p7=tuple(sq);lu=tuple(nn)
   p6=tuple(hr[x]for x in range(19));nD=list(rle)
  mB=0;ma=0;hW=0
  if kO=="stored":
   mB=m*wlit;k4+=mB
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mB,
    k4))
   element_bases.append(mB)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hS[sym_of[arg]];ma+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dc(ell);dsym,_db,dextra=ct(arg)
     charge=(hS[lsym]+lextra+fa[dsym]+dextra);hW+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hx=chunk[start:start+ell]
     for x in set(hx):
      covering_counts[x]+=1
     for x in hx:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mB+=charge;k4+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k4))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  p4=(0 if kO=="stored"else hS[256])
  if kO!="stored":
   k4+=p4
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,p4,
    k4))
   element_bases.append(p4);counts["eob"]+=1
  if kO=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mB+p4))%8
  gzip_header=80+cM;trailer=64;gs=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gs=0
  hX=(gzip_header+block_header+gs+mB+
   p4+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gs;split["tokens"]+=mB;split["eob"]+=p4
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,ma+hW,ma,hW
   ,gzip_header,block_header,gs,mB,p4,padding,
   trailer,hX))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":p7
  ,"dist_lengths":lu,"cl_lengths":p6,"rle":nD,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def o3(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j8=False,kO="dynamic",container_mode="primary",
 jK=None,cM=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 wlit=max(1,m9(v))if v else 0
 if jK:
  chunks=[seq[i:i+jK]for i in range(0,n,jK)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 k4=0;decoded=[];ok=True;p7=tuple(0 for _ in range(286))
 lu=tuple(0 for _ in range(30));p6=tuple(0 for _ in range(19))
 nD=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jK if jK else 0);m=len(chunk)
  e8=gW(set(chunk))
  sym_of={x:i for i,x in enumerate(e8)};raw=[]
  if kO=="stored":
   raw=[]
  elif kO=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kC(chunk,i,window,max_len,overlap,j8);emit=ell<min_match
    if lazy and not emit and i+1<m:
     p2,_dn=kC(chunk,i+1,window,max_len,overlap,j8
      )
     if p2>=ell+1:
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
    ll_freq[dc(ell)[0]]+=1;dist_freq[ct(arg)[0]]+=1
  if kO!="stored":
   ll_freq[256]+=1
  if kO in("dynamic","static"):
   hS=bS(ll_freq,list(range(286)),15)
   fa=bS(dist_freq,list(range(30)),15)
  elif kO=="fixed":
   hS={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fa={x:5 for x in range(30)}
  else:
   hS={x:0 for x in range(286)};fa={x:0 for x in range(30)}
  sq=[hS[x]for x in range(286)]
  nn=[fa[x]for x in range(30)]
  if kO in("dynamic","static"):
   rle=mS(sq+nn);rS=Counter(sym for sym,_t,_e in rle)
   hr=bS(rS,list(range(19)),7)
   table=sum(hr[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kO=="fixed":
   rle=[];hr={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hr={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   p7=tuple(sq);lu=tuple(nn)
   p6=tuple(hr[x]for x in range(19));nD=list(rle)
  mB=0;ma=0;hW=0
  if kO=="stored":
   mB=m*wlit;k4+=mB
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mB,
    k4))
   element_bases.append(mB)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hS[sym_of[arg]];ma+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dc(ell);dsym,_db,dextra=ct(arg)
     charge=(hS[lsym]+lextra+fa[dsym]+dextra);hW+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hx=chunk[start:start+ell]
     for x in set(hx):
      covering_counts[x]+=1
     for x in hx:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mB+=charge;k4+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k4))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  p4=(0 if kO=="stored"else hS[256])
  if kO!="stored":
   k4+=p4
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,p4,
    k4))
   element_bases.append(p4);counts["eob"]+=1
  if kO=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mB+p4))%8
  zlib_header=16+cM;trailer=32;gs=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gs=0
  hX=(zlib_header+block_header+gs+mB+
   p4+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gs;split["tokens"]+=mB;split["eob"]+=p4
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,ma+hW,ma,hW
   ,zlib_header,block_header,gs,mB,p4,padding,
   trailer,hX))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":p7
  ,"dist_lengths":lu,"cl_lengths":p6,"rle":nD,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rD(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j8=False,kO="dynamic",container_mode="primary",
 jK=None,cM=0):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 wlit=max(1,m9(v))if v else 0
 if jK:
  chunks=[seq[i:i+jK]for i in range(0,n,jK)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 k4=0;decoded=[];ok=True;p7=tuple(0 for _ in range(286))
 lu=tuple(0 for _ in range(30));p6=tuple(0 for _ in range(19))
 nD=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jK if jK else 0);m=len(chunk)
  e8=gW(set(chunk))
  sym_of={x:i for i,x in enumerate(e8)};raw=[]
  if kO=="stored":
   raw=[]
  elif kO=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kC(chunk,i,window,max_len,overlap,j8);emit=ell<min_match
    if lazy and not emit and i+1<m:
     p2,_dn=kC(chunk,i+1,window,max_len,overlap,j8
      )
     if p2>=ell+1:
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
    ll_freq[dc(ell)[0]]+=1;dist_freq[ct(arg)[0]]+=1
  if kO!="stored":
   ll_freq[256]+=1
  if kO in("dynamic","static"):
   hS=bS(ll_freq,list(range(286)),15)
   fa=bS(dist_freq,list(range(30)),15)
  elif kO=="fixed":
   hS={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fa={x:5 for x in range(30)}
  else:
   hS={x:0 for x in range(286)};fa={x:0 for x in range(30)}
  sq=[hS[x]for x in range(286)]
  nn=[fa[x]for x in range(30)]
  if kO in("dynamic","static"):
   rle=mS(sq+nn);rS=Counter(sym for sym,_t,_e in rle)
   hr=bS(rS,list(range(19)),7)
   table=sum(hr[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kO=="fixed":
   rle=[];hr={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hr={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   p7=tuple(sq);lu=tuple(nn)
   p6=tuple(hr[x]for x in range(19));nD=list(rle)
  mB=0;ma=0;hW=0
  if kO=="stored":
   mB=m*wlit;k4+=mB
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mB,
    k4))
   element_bases.append(mB)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hS[sym_of[arg]];ma+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dc(ell);dsym,_db,dextra=ct(arg)
     charge=(hS[lsym]+lextra+fa[dsym]+dextra);hW+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hx=chunk[start:start+ell]
     for x in set(hx):
      covering_counts[x]+=1
     for x in hx:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mB+=charge;k4+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     k4))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  p4=(0 if kO=="stored"else hS[256])
  if kO!="stored":
   k4+=p4
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,p4,
    k4))
   element_bases.append(p4);counts["eob"]+=1
  if kO=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mB+p4))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cM if mi==0 else 0;gs=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gs=0
  hX=(local_header+central_directory+eocd+extra+block_header+
   gs+mB+p4+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gs;split["tokens"]+=mB;split["eob"]+=p4
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,ma+hW,ma,hW
   ,local_header,block_header,gs,mB,p4,padding,
   central_directory,eocd,extra,hX))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":p7
  ,"dist_lengths":lu,"cl_lengths":p6,"rle":nD,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if kO=="stored"else 8)}
iz=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def iL(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(iz,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fP(header):
 return sum(header)
def rq(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",le=None):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if le:
  chunks=[seq[i:i+le]for i in range(0,n,le)]or[[]]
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
 f1=0;jk=0
 if fmt in("pax","longname"):
  f1=1;jk=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 ec=0;fU=0;e7=0;jz=0;ed=0
 k4=0;decoded=[];ok=True;hG=None;lv=0;qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rn=m*wlit;data_bytes=dict_bytes+(rn+7)//8;data_bits=rn
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  hn=((data_bytes+511)//512)*512 if data_bytes else 0
  m7=hn-data_bytes
  hdr=iL(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hG=hdr;lv=data_bytes
  jz+=4096;ed+=8*hn;ec+=data_bits
  fU+=byte_pad;e7+=m7;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=hn//512
  oo.append((ei,m,fmt,data_mode,m,4096,8*hn,8*m7+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   k4+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 p3=8*512*end_blocks
 subtotal_bytes=512*f1+(512 if f1 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in oo)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jQ=8*record_bytes;lj=8*jk;nz=len(chunks)
 split={"header_name":800*nz,"header_rest":3296*nz,
  "extra_entry":lj,"data_bits":ec,"dictionary":8*
  dict_bytes*nz if data_mode=="dictionary"else 0,"byte_padding":
  fU,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in oo)),"end_blocks":p3,"record_padding":
  jQ}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=ec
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
 checksum=fP(hG)if hG else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":nz,
  "chunk_size":le or 0,"window":blocking,"per_chunk":tuple(
  oo),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":ed,"packed_bytes":
  ed//8,"metadata":{"bytes":total_bytes,"pack":nz,
  "unpack":end_blocks,"files":nz+f1,"name_bytes":len(
  name)},"lit_bits":ec,"rep_bits":fU,"exp_bits":
  split["block_padding"],"uncomp_bits":jQ,"files":nz+
  f1,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":lv,
  "data_blocks_bytes":((lv+511)//512)*512 if lv else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gE=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gI(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mQ(fmt,lF,qJ):
 total=lF+qJ+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eS(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nj(seq,fmt="newc",trailer=True,archive_block=512,og=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 le=None):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if le:
  chunks=[seq[i:i+le]for i in range(0,n,le)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  name=b"x"
 elif og=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 ec=0;fU=0;k4=0;decoded=[];ok=True;qX=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 lw=();lv=0;jo=0;fc=0;subtotal_bytes=0
 def jk(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def mX(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jk(kind)
  hdr,_vals=gI(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mQ(fmt,len(hdr),len(ename));dpad=eS(fmt,len(edata))
  tc=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tc
  subtotal_bytes+=tc;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  mX(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  hdr,vals=gI(name,data_bytes,fmt=fmt,check=check)
  npad=mQ(fmt,len(hdr),len(name));dpad=eS(fmt,data_bytes)
  if ei==0:
   lw=vals;lv=data_bytes;jo=check;fc=dpad
  sv=6 if fmt!="binary"else 2;split["header_magic"]+=8*sv
  split["header_fields"]+=8*(len(hdr)-sv);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jg=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jg
  ec+=data_bits;fU+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oo.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 if extra_entry=="hardlink":
  mX("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gI(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mQ(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  iO=(-subtotal_bytes)%archive_block
 else:
  iO=0
 split["archive_padding"]=8*iO;total=sum(split.values())
 h7=ec
 if container_mode=="data_only":
  total=h7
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
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nz=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nz,"chunk_size":le or 0,"window":archive_block,
  "per_chunk":tuple(oo),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(lv+fc),
  "packed_bytes":lv+fc,"metadata":{"bytes":
  total_bytes,"pack":nz,"unpack":1 if trailer else 0,"files":
  nz+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":ec,"rep_bits":fU,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  nz+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jo,"check_hex":"%08x"%jo,
  "data_bytes":lv,"data_padded_bytes":lv+fc,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":iO,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":lw,
  "header_hex":tuple("%08x"%x for x in lw),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":oo[0][5]//8 if oo else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
kd=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mO=b"!<arch>\n";ew=b"!<thin>\n"
def ko(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gG(data_bytes):
 return data_bytes%2
def rM(seq,fmt="primary",og="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",le=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if le:
  chunks=[seq[i:i+le]for i in range(0,n,le)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="x/"
 elif og=="no_slash":
  member_name="identifiers"
 elif og=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 ec=0;fU=0;k4=0;decoded=[];ok=True;qX=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 lw=();f5=();lv=0;fc=0;lm=()
 f2=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mY(j7):
  nonlocal lm,f2
  hdr,vals,renders=ko("//",len(j7),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gG(len(j7));tc=60+len(j7)+dpad
  split["extra_member"]+=8*tc;counts["extra_member"]+=1;lm=vals
  f2=renders
 if fmt=="gnu"or og=="long":
  mY((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=ko("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;lm=vals
  f2=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
   name_field="#1/11";mt=data_bytes+11;split["extra_member"]+=88
   dpad=gG(mt)
  elif fmt=="gnu"or og=="long":
   name_field="/0";mt=data_bytes;dpad=gG(data_bytes)
  else:
   name_field=member_name;mt=data_bytes;dpad=gG(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=ko(name_field,mt,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   lw=vals;f5=renders;lv=data_bytes;fc=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;ec+=data_bits
  fU+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  oo.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 total=sum(split.values());h7=0 if fmt=="thin"else ec
 if container_mode=="data_only":
  total=h7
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
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nz=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nz,"chunk_size":le or 0,"window":68,"per_chunk":tuple(
  oo),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else lv)+
  fc),"packed_bytes":(0 if fmt=="thin"else lv)+
  fc,"metadata":{"bytes":total_bytes,"pack":nz,
  "unpack":extra_n,"files":nz+extra_n,"name_bytes":len(member_name
  )},"lit_bits":ec,"rep_bits":fU,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":nz+
  extra_n,"extra_n":extra_n,"archive_blocks":nz+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":lv,"check_hex":str(
  lv).ljust(10),"data_bytes":lv,"data_padded_bytes":
  lv+fc,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fc,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":lw,
  "header_hex":f5,"trailer_vals":lm,"trailer_hex":
  f2,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eE=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dH=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mW(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gV(value):
 return len(mW(value))
def kG(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kF(fields):
 size=len(fields);body=mW(size)+fields;crc=kG(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dY(solid=False):
 fields=(mW(1)+mW(0)+mW(1 if solid else 0))
 return kF(fields)
def eY():
 fields=(mW(5)+mW(0)+mW(0))
 return kF(fields)
def dX(name,data_bytes,rw=None):
 if rw is None:
  rw=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rw,32,0,2,len(name_b))
 fields=b"".join(mW(x)for x in vals)+name_b;block,crc,size=kF(fields)
 renders=tuple(tuple(mW(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gV(size)),("type",1),(
  "header_flags",1),("data_size",gV(data_bytes)),("file_flags",
  1),("unpacked_size",gV(rw)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gV(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def q1(seq,rar4=False,solid=False,extra_block=None,og=
 "primary",container_mode="primary",data_mode="wlit",le=None,
 gr=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if le or gr:
  size=le or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="x"
 elif og=="long":
  member_name="a"*101
 elif og=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 ec=0;fU=0;k4=0;decoded=[];ok=True;qX=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 jm={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*jm[extra_block];counts["extra_member"]+=1
 first={};tl=len(chunks)if gr else 1;oF=7 if rar4 else 8
 l4=13 if rar4 else 8;split["signature"]+=8*oF*tl
 split["main_header"]+=8*l4*tl;split["end_header"]+=64*tl
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  directory=og=="directory";stored=0 if directory else data_bytes
  rw=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dX(member_name,stored,
   rw)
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
  ec+=data_bits;fU+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oo.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 total=sum(split.values())
 h7=0 if og=="directory"else ec
 if container_mode=="data_only":
  total=h7
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  nq=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in nq)
  for k in nq:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nz=len(chunks);total_bytes=total//8
 main_block,main_crc,l6=dY(solid)
 nx,r8,ny=eY()
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nz,"chunk_size":(le or 4096)if(le or
  gr)else 0,"window":51,"per_chunk":tuple(oo),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":nz,"unpack":extra_n,
  "files":nz+extra_n,"name_bytes":len(member_name)},"lit_bits":
  ec,"rep_bits":fU,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":nz+extra_n,"extra_n"
  :extra_n,"archive_blocks":nz+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mW(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+nz+extra_n+(2*(tl-1)if gr else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,l6,r8,ny),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,ny,r8),
  "trailer_hex":tuple(tuple(mW(x))for x in(5,0,0)),"magic":
  dH if rar4 else eE,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
ex=tuple(b"MSCF")
def pp(value):
 return int(value).to_bytes(2,"little")
def pq(value):
 return int(value).to_bytes(4,"little")
def pJ(seq,gw=0,reserved_area=False,oq=False,
 set_id=0,nO=0,og="primary",container_mode="primary",
 data_mode="wlit",le=None,jr=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le or jr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="x"
 elif og=="long":
  member_name="a"*101
 elif og=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=og=="directory";files=len(chunks)
 folders=files if jr else 1
 jk=12 if reserved_area else 24 if oq else 0
 extra_n=1 if reserved_area else 2 if oq else 0
 flags=0x0004 if reserved_area else 0x0003 if oq else 0
 coff_files=36+jk+8*folders;hp=16+len(member_name)+1
 data_start=coff_files+hp*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oo=[];kW=[];ec=0
 fU=0;k4=0;decoded=[];ok=True;qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  ec+=data_bits;fU+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oo.append((ei,m,"cab",data_mode,m,8*hp,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 total_blocks=sum(r["blocks"]for r in kW)
 ik=sum(r["stored"]for r in kW)
 total_bytes=data_start+ik+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jr:
  for row in kW:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 b1=[r["blocks"]for r in kW]if jr else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if oq else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else ec,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fU}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());h7=0 if directory else ec
 if container_mode=="data_only":
  total=h7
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
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0]
 jp=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nO,folder_starts[0],total_blocks,gw,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pq(total_bytes)),tuple(pq(
  coff_files)),tuple(pq(folder_starts[0])),tuple(pp(
  total_blocks)),tuple(pp(gw)),tuple(pq(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(oo)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pq(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  ik,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,jp,jp,first["blocks"]),
  "trailer_hex":(tuple(pq(0)),tuple(pp(jp)),tuple(
  pp(jp))),"magic":ex,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hp,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gw
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  b1),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rG=(0x60,0xEA)
def pn(value):
 return int(value).to_bytes(2,"little")
def po(value):
 return int(value).to_bytes(4,"little")
def pm(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pD(seq,method=0,nE=None,extended=False,d8=0
 ,file_comment=0,og="primary",container_mode="primary",data_mode=
 "wlit",le=None):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="x"
 elif og=="long":
  member_name="a"*101
 elif og=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 g8="identifiers.arj";directory=og=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);l5={"volume":0x04,"chapter":0x08}.get(nE,0)
 file_flags=0x01 if nE=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if d8 else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(g8)+1+d8+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oo=[];kW=[];ec=0
 fU=0;k4=0;decoded=[];ok=True;qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ec+=data_bits;fU+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oo.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 ik=sum(r["stored"]for r in kW)
 total_bytes=main_block+files*file_block+ik+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(g8),"main_name_nul":8
  ,"main_comment":8*d8,"main_comment_nul":8,"main_crc":32,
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
  directory else ec,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fU,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());h7=0 if directory else ec
 if container_mode=="data_only":
  total=h7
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
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0];archive_blocks=files+2
 l3=(pn(0xEA60)+pn(30)+bytes([30,11,1,2,l5,0,
  2,0])+po(0)+po(0)+po(total_bytes)+po(0)+
  pn(0)+pn(0)+bytes([0,0]))
 assert len(l3)==34
 main_crc=pm(l3+g8.encode()+b"\x00"+b"c"*
  d8+b"\x00")
 lr=(pn(0xEA60)+pn(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+po(0)+po(first["stored"])+
  po(first["stored"])+po(pm(first["payload"]))+pn
  (0)+pn(0x20)+pn(0))
 assert len(lr)==34
 file_crc=pm(lr+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,l5,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pm(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(l3),tuple(g8.encode()),(0,),tuple(
  po(main_crc)),tuple(lr),tuple(member_name.encode()),(0,),
  tuple(po(file_crc)),tuple(pn(0xEA60)+pn(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(oo),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(po(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  ik,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,l5,file_flags),"trailer_hex":(
  tuple(pn(0xEA60)),tuple(pn(0)),tuple(po(main_crc))),
  "magic":rG,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,l5,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
iy="-lh0-"
def pv(value):
 return int(value).to_bytes(2,"little")
def pw(value):
 return int(value).to_bytes(4,"little")
def kB(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def fH(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qo(seq,method="-lh0-",level=1,f0=None,og=
 "primary",container_mode="primary",data_mode="wlit",le=None):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="x"
 elif og=="long":
  member_name="a"*101
 elif og=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=og=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fH(f0)
 extra_n=1 if f0 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cO=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 kW=[];ec=0;fU=0;k4=0;decoded=[];ok=True
 qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ec+=data_bits;fU+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oo.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 ik=sum(r["stored"]for r in kW)
 total_bytes=files*header_block+ik+1;sh=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sh*files,"os_id":8*sh*files,"extended_size":16*sh*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else ec,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fU,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());h7=0 if directory else ec
 if container_mode=="data_only":
  total=h7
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
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0];archive_blocks=files+1
 crc16=kB(first["payload"])
 body=(method.encode()+pw(first["stored"])+pw(first["stored"]
  )+pw(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pv(crc16)+b"U"+pv(len(extended_data)))
 assert len(body)==cO;checksum=sum(body)%256
 mt=(pv(cO)if level==2 else bytes([
  cO]))
 header_bytes=(mt+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cO,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mt),(checksum,),tuple(method.encode()),tuple(
  pw(first["stored"])),tuple(member_name.encode()),tuple(pv(
  crc16)),(0x55,)if level else(),tuple(pv(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(oo),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ik,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pv(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
iu=2;it=0x1A
def pk(value):
 return int(value).to_bytes(2,"little")
def pl(value):
 return int(value).to_bytes(4,"little")
def kp(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pC(seq,method=2,og="primary",container_mode="primary",
 data_mode="wlit",le=None):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="x"
 elif og=="long13":
  member_name="a"*13
 elif og=="truncated":
  member_name=("a"*101)[:13]
 elif og=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 lq=member_name[:13];sH=13-len(lq)
 directory=og=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oo=[];kW=[];ec=0
 fU=0;k4=0;decoded=[];ok=True;qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ec+=data_bits;fU+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oo.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 ik=sum(r["stored"]for r in kW)
 total_bytes=files*header_block+ik+2
 split={"marker":8*files,"method":8*files,"filename":8*len(lq)*
  files,"nul_padding":8*sH*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else ec,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fU,
  "end_marker":16}
 total=sum(split.values());h7=0 if directory else ec
 if container_mode=="data_only":
  total=h7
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
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0];archive_blocks=files+1
 crc16=kp(first["payload"]);field=lq.encode()+bytes(sH)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pl(first["stored"])+
  pk(0x0021)+pk(0)+pk(crc16)+pl(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,lq,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(lq),sH,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pl(first["stored"
  ])),tuple(pk(0x0021)),tuple(pk(crc16)),tuple(pl(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(oo),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ik,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sH,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(pk(crc16))),"magic":(
  0x1A,method),"namesize":len(lq),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(lq),sH),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
iA=0;pf=0xFDC4A7DC
def pz(value):
 return int(value).to_bytes(2,"little")
def pA(value):
 return int(value).to_bytes(4,"little")
def kJ(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def kK(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rE(seq,method=0,og="primary",container_mode="primary",
 data_mode="wlit",le=None,d8=0,fY=0,
 tk=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="x"
 elif og=="long13":
  member_name="a"*13
 elif og=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 lq=member_name[:13];sH=13-len(lq);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if d8 else 0)+(1 if fY else 0)+(1 if
  tk else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oo=[];kW=[];ec=0
 fU=0;k4=0;decoded=[];ok=True;qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ec+=data_bits;fU+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oo.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 ik=sum(r["stored"]for r in kW)
 jk=d8+files*(fY+tk)
 total_bytes=archive_block_bytes+d8+files*header_block+jk\
  -d8+ik
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(lq)*files,
  "nul_padding":8*sH*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jk,"data_bits":0 if directory else ec,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fU}
 total=sum(split.values());h7=0 if directory else ec
 g7=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 ld=tuple(k for k in split if k not in g7 and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=h7
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in g7)
  for k in g7:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in ld)
  for k in ld:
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
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0];archive_blocks=files+1
 crc16=kJ(first["payload"]);field=lq.encode()+bytes(sH)
 assert len(field)==13;first_offset=archive_block_bytes+d8;offsets=[]
 pos=first_offset
 for r in kW:
  offsets.append(pos);pos+=header_block+tk+fY+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kJ(first["payload"])
 crc32=kK(first["payload"])
 bY=archive_block_bytes if d8 else 0
 cJ=(offsets[0]+header_block+tk if fY else
  0)
 next_offset=offsets[1]if files>1 else 0
 fT=(pA(pf)+pA(first_offset)+pA(0)+
  bytes([2,10])+pA(bY)+pz(d8)+
  bytes(12)+bytes(2))
 assert len(fT)==34
 jg=(pA(pf)+pA(next_offset)+pA(offsets[0
  ])+pz(0x0021)+pz(0)+pz(crc16)+pA(first["stored"
  ])+pA(first["stored"])+bytes([2,10,deleted,0])+pA(
  cJ)+pz(fY)+field+bytes([tk,0])+
  pA(crc32)+bytes(1))
 assert len(jg)==header_block;header_bytes=fT+jg
 checksum=crc16
 header_vals=(pf,first_offset,0,2,10,bY,
  d8,12,pf,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cJ,
  fY,lq,tk,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(lq),sH,13,method)
 header_hex=(tuple(pA(pf)),tuple(pA(first_offset)),
  tuple(pA(0)),(2,),(10,),tuple(pA(bY)),
  tuple(pz(d8)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pA(pf)),tuple(pA(next_offset)),tuple(pA(
  offsets[0])),tuple(pz(0x0021)),tuple(pz(0)),tuple(pz(
  crc16)),tuple(pA(first["stored"])),tuple(pA(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pA(cJ)),tuple(
  pz(fY)),tuple(field),(tk,),(0,),tuple(pA(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(oo),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ik,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sH,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pz(crc16))),"magic":(
  pf,),"namesize":len(lq),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(lq),sH),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
ki=b"PACK"
def px(value):
 return int(value).to_bytes(4,"little")
def qV(seq,og="primary",container_mode="primary",data_mode=
 "wlit",le=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="x"
 elif og=="long56":
  member_name="a"*56
 elif og=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 lq=member_name[:56];sH=56-len(lq);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 kW=[];ec=0;fU=0;k4=0;decoded=[];ok=True
 qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ec+=data_bits;fU+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oo.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 ik=sum(r["stored"]for r in kW);jk=0
 total_bytes=archive_block_bytes+ik+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(lq)*files,"nul_padding":8*sH*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  ec,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fU}
 total=sum(split.values());h7=ec
 g7=("magic","directory_offset","directory_length")
 ld=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=h7
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in g7)
  for k in g7:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ld)
  for k in ld:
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
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0];archive_blocks=files+1
 field=lq.encode()+bytes(sH);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kW:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kW:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fT=(ki+px(dir_offset)+px(dir_length))
 assert len(fT)==12
 jg=(field+px(offsets[0])+px(first["stored"]))
 assert len(jg)==header_block;header_bytes=fT+jg
 header_vals=("PACK",dir_offset,dir_length,lq,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lq),sH,56,0,layout,data_mode)
 header_hex=(tuple(ki),tuple(px(dir_offset)),tuple(px
  (dir_length)),tuple(field),tuple(px(offsets[0])),tuple(px(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(oo),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ik,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sH,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  lq),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(lq),sH),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
kl=b"PWAD"
def py(value):
 return int(value).to_bytes(4,"little")
def ry(seq,og="primary",l0="primary",container_mode=
 "primary",data_mode="wlit",le=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="X"
 elif og=="lower":
  member_name="identifi"
 elif og=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 lq=member_name[:8];sH=8-len(lq)
 magic=b"IWAD"if l0=="iwad"else kl;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 kW=[];ec=0;fU=0;k4=0;decoded=[];ok=True
 qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ec+=data_bits;fU+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oo.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 ik=sum(r["stored"]for r in kW);jk=0
 total_bytes=archive_block_bytes+ik+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(lq)*files,"nul_padding":8*
  sH*files,"extra_entry":0,"data_bits":ec,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fU}
 total=sum(split.values());h7=ec
 g7=("magic","numlumps","infotableofs")
 ld=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=h7
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in g7)
  for k in g7:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ld)
  for k in ld:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0];archive_blocks=files+1
 field=lq.encode()+bytes(sH);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kW:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kW:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fT=(magic+py(files)+py(dir_offset))
 assert len(fT)==12
 jg=(py(offsets[0])+py(first["stored"])+field)
 assert len(jg)==header_block;header_bytes=fT+jg
 header_vals=(magic.decode(),files,dir_offset,lq,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lq),sH,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(py(files)),tuple(py(
  dir_offset)),tuple(py(offsets[0])),tuple(py(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(oo),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ik,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sH,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(lq),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lq),sH),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ez=b"KenSilverman"
def pr(value):
 return int(value).to_bytes(4,"little")
def qb(seq,og="primary",rk="primary",container_mode=
 "primary",data_mode="wlit",le=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="X.DAT"
 elif og=="lower":
  member_name="identifi.dat"
 elif og=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 lq=member_name[:12];sH=12-len(lq)
 signature=b"kensilverman"if rk=="lower_sig"else ez;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 kW=[];ec=0;fU=0;k4=0;decoded=[];ok=True
 qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ec+=data_bits;fU+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oo.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 ik=sum(r["stored"]for r in kW);jk=0
 total_bytes=archive_block_bytes+ik+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(lq)*files
  ,"nul_padding":8*sH*files,"size":32*files,"extra_entry":0,
  "data_bits":ec,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fU}
 total=sum(split.values());h7=ec
 g7=("signature","numfiles");ld=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=h7
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in g7)
  for k in g7:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ld)
  for k in ld:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0];archive_blocks=files+1
 field=lq.encode()+bytes(sH);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in kW:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in kW:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fT=(signature+pr(files));assert len(fT)==16
 jg=(field+pr(first["stored"]));assert len(jg)==header_block
 header_bytes=fT+jg
 header_vals=(signature.decode(),files,dir_offset,lq,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lq),sH,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pr(files)),tuple(pr(
  dir_offset)),tuple(field),tuple(pr(first["stored"])),tuple(
  pr(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(oo),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ik,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sH,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lq),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lq),sH),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eB=b"DHF"
def pt(value):
 return int(value).to_bytes(4,"little")
def qe(seq,og="primary",rk="primary",container_mode=
 "primary",data_mode="wlit",le=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 size=le
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if og=="short":
  member_name="X.DAT"
 elif og=="lower":
  member_name="identifiers.d"
 elif og=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 lq=member_name[:13];sH=13-len(lq)
 signature=b"dhf"if rk=="lower_sig"else eB;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oo=[]
 kW=[];ec=0;fU=0;k4=0;decoded=[];ok=True
 qX=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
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
  kW.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ec+=data_bits;fU+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oo.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
   elements.append((len(elements)+1,ei,"literal",qX+t+1,1,(x,index[
    x]),charge,k4))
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
  qX+=m
 ik=sum(r["stored"]for r in kW);jk=0
 total_bytes=archive_block_bytes+ik+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(lq)*files
  ,"nul_padding":8*sH*files,"size":32*files,"extra_entry":0,
  "data_bits":ec,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fU}
 total=sum(split.values());h7=ec
 g7=("signature","numfiles");ld=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=h7
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in g7)
  for k in g7:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ld)
  for k in ld:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-h7
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kW[0];archive_blocks=files+1
 field=lq.encode()+bytes(sH);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in kW:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in kW:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fT=(signature+pt(files));assert len(fT)==7
 jg=(field+pt(first["stored"]));assert len(jg)==header_block
 header_bytes=fT+jg
 header_vals=(signature.decode(),files,dir_offset,lq,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lq),sH,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pt(files)),tuple(pt(
  dir_offset)),tuple(field),tuple(pt(first["stored"])),tuple(
  pt(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  h7,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(oo),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ik,"packed_bytes":ik,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ec,"rep_bits":
  fU,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ik,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sH,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lq),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lq),sH),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ix=b"(This file must be converted with BinHex 4.0)"
fy=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fy)==64;assert len(ix)==45
def kx(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dP(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gN(data):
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
def ky(data,rf):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rf and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qf(seq,iQ="primary",line_mode="lf",wrap=64,og=
 "primary",oQ="primary",gn="empty",rc="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if og=="short":
  member_name="X.DAT"
 elif og=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oP="BINA"if oQ=="bina_muse"else"TEXT"
 rW="MUSE"if oQ=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 q6=payload if gn=="copy"else b"";name_bytes=member_name.encode()
 lG=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oP.
  encode()+rW.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(q6).to_bytes(4,"big"))
 lC=kx(lG);pU=kx(payload)
 ib=kx(q6);header=lG+lC.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pU.to_bytes(2,"big")+q6+ib.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=lG+payload+q6
 else:
  binary=(header+payload+pU.to_bytes(2,"big")+q6+ib
   .to_bytes(2,"big"))
 hk=len(binary)
 if rc=="run":
  rle,escaped=gN(binary)
 else:
  rle,escaped=dP(binary)
 oA=len(rle);encoded_chars=(8*oA+5)//6
 qU=encoded_chars*6-8*oA
 acc=int.from_bytes(rle,"big")<<qU if oA else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fy[(acc>>shift)&63])
 r7="".join(chars).encode();assert len(r7)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[r7[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lO=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=ix
 if iQ in("no_banner","banner_excluded"):
  iR=b"";iP=0;e5=0
 elif iQ=="banner_no_lf":
  iR=banner;iP=8*len(banner);e5=0
 else:
  iR=banner+eol;iP=8*len(banner);e5=8*len(eol)
 if iQ=="colons_lfs_excluded":
  text=banner+r7
  split={"banner":iP,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(iR+b":"+body+b":"+eol)
  split={"banner":iP,"banner_lf":e5,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lO,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if iQ not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if iQ=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif iQ=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if iQ!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=r7:
   ok=False
  rev={c:i for i,c in enumerate(fy)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qU and value&((1<<qU)-1):
   ok=False
  rb=(value>>qU).to_bytes(oA,"big")if oA else b""
  if rb!=rle:
   ok=False
  i1=ky(rb,rc=="run")
  if i1!=binary:
   ok=False
  if container_mode=="no_header":
   fork=i1[:data_bytes]if i1 else b""
   rest=i1[data_bytes:]if i1 else b""
   if len(rest)!=4+len(q6):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pU:
    ok=False
   elif rest[2:2+len(q6)]!=q6:
    ok=False
   elif int.from_bytes(rest[2+len(q6):],"big")!=ib:
    ok=False
  elif container_mode=="no_crcs":
   fork=i1[len(lG):len(lG)+data_bytes]if i1 else b""
   if i1[:len(lG)]!=lG:
    ok=False
  else:
   if i1[:len(header)]!=header:
    ok=False
   fork=i1[len(header):len(header)+data_bytes]if i1 else b""
   tail=i1[len(header)+data_bytes:]if i1 else b""
   if len(tail)!=4+len(q6):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pU:
    ok=False
   elif tail[2:2+len(q6)]!=q6:
    ok=False
   elif int.from_bytes(tail[2+len(q6):],"big")!=ib:
    ok=False
   if kx(lG)!=lC:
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
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(ix.decode(),member_name,0,oP,rW,0,
  data_bytes,len(q6),lC,pU,ib,hk,
  oA,escaped,encoded_chars,lO,qU,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oP.encode()),tuple(rW.
  encode()),tuple(lC.to_bytes(2,"big")),tuple(pU.to_bytes(2
  ,"big")),tuple(ib.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(q6)),("encoded_chars",encoded_chars),("lines"
  ,lO))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":oo,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*oA,"packed_bytes":oA,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":jz,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":hk,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":hk,"archive_pad_bytes":qU,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(lC,pU,
  ib,escaped),"trailer_hex":(tuple(lC.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(ix.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lO,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":r7}
def cE(data,o1):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if o1=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cD(chars,o1):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if o1=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rx(seq,op="644",og="primary",line_mode="lf",
 o1="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if og=="short":
  member_name="X.DAT"
 elif og=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=op;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jB=f"begin {perm} {member_name}";jA=jB.encode()+eol
 o0=b"`"if o1=="backtick"else b" ";zero_line=o0+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mc=len(chunks);fX=[];nG=0;space_count=0;k6=[]
 for chunk in chunks:
  enc,pad,spaces=cE(chunk,o1);nG+=pad
  space_count+=spaces;fX.append(enc)
  if container_mode=="length_excluded":
   k6.append(enc)
  else:
   k6.append(bytes([32+len(chunk)])+enc)
 r7=b"".join(fX);encoded_chars=len(r7)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qK=container_mode in("no_header_end","header_end_excluded")
 ly=b""if qK else jA;lz=b""if qK else end_line
 body=b"".join(line+eol for line in k6)
 text=ly+body+zero_line+lz
 split={"header":0 if qK else 8*len(jB),"header_lf":0 if
  qK else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mc,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mc,"zero_line":8*len(zero_line),
  "end_line":0 if qK else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  h6=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=o0:
    length=raw[0]-32;r6=4*((length+2)//3)
    kU=cD(raw[1:1+r6],o1)
    if kU is None or length<1:
     ok=False
     break
    parts.append(kU[:length]);raw=raw[1+r6:]
   if raw!=o0:
    ok=False
   h6=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=o0:
    ok=False;eb=lines
   else:
    eb=lines[:-1]
   if len(eb)!=mc:
    ok=False
   parts=[]
   for line in eb:
    if container_mode=="length_excluded":
     kU=cD(line,o1)
     if kU is None:
      ok=False;kU=b""
     parts.append(kU)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kU=cD(line[1:],o1)
     if kU is None:
      ok=False;kU=b""
     parts.append(kU[:length])
   h6=b"".join(parts)
   if container_mode=="length_excluded":
    h6=h6[:data_bytes]
  if h6!=payload:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"uue",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,int(perm),o1,chunk_size,
  data_bytes,mc,len(jA),encoded_chars,nG,byte_pad
  ,len(text),mc,mc,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jB.encode()),tuple(o0),tuple(b"end"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("chunks",
  mc),("encoded_chars",encoded_chars),("length_chars",mc)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oo,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nG,"archive_pad_bytes":nG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mc,encoded_chars,nG,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"crc32":0,
  "archive_block_bytes":len(jA)+len(zero_line)+len(end_line),
  "dir_offset":len(jA),"dir_length":mc,"offsets":(len(
  jA),),"header_bytes":jA,"uue_text":text,"uue_data":
  payload,"uue_encoded":r7}
gB=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cG(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];kc=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    kc+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gB[group])
 return bytes(out),pad,kc
def cF(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gB:
    group=gB.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rA(seq,op="644",og="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if og=="short":
  member_name="X.DAT"
 elif og=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=op;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jB=f"begin {perm} {member_name}";jA=jB.encode()+eol
 o0=b" "if alphabet_mode=="uue"else b"+";zero_line=o0+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mc=len(chunks);fX=[];nG=0;zero_count=0;k6=[]
 for chunk in chunks:
  enc,pad,zeros=cG(chunk,alphabet_mode);nG+=pad
  zero_count+=zeros;fX.append(enc)
  if container_mode=="length_excluded":
   k6.append(enc)
  else:
   if alphabet_mode=="uue":
    jF=bytes([32+len(chunk)])
   else:
    jF=gB[len(chunk):len(chunk)+1]
   k6.append(jF+enc)
 r7=b"".join(fX);encoded_chars=len(r7)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qK=container_mode in("no_header_end","header_end_excluded")
 ly=b""if qK else jA;lz=b""if qK else end_line
 body=b"".join(line+eol for line in k6)
 text=ly+body+zero_line+lz
 split={"header":0 if qK else 8*len(jB),"header_lf":0 if
  qK else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mc,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mc,"zero_line":8*len(zero_line),
  "end_line":0 if qK else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  h6=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=o0:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gB:
     length=gB.index(raw[0])
    else:
     length= -1
    r6=4*((length+2)//3)
    kU=cF(raw[1:1+r6],alphabet_mode)
    if kU is None or length<1:
     ok=False
     break
    parts.append(kU[:length]);raw=raw[1+r6:]
   if raw!=o0:
    ok=False
   h6=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=o0:
    ok=False;eb=lines
   else:
    eb=lines[:-1]
   if len(eb)!=mc:
    ok=False
   parts=[]
   for line in eb:
    if container_mode=="length_excluded":
     kU=cF(line,alphabet_mode)
     if kU is None:
      ok=False;kU=b""
     parts.append(kU)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gB:
      length=gB.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kU=cF(line[1:],alphabet_mode)
     if kU is None:
      ok=False;kU=b""
     parts.append(kU[:length])
   h6=b"".join(parts)
   if container_mode=="length_excluded":
    h6=h6[:data_bytes]
  if h6!=payload:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"xxe",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mc,len(jA),encoded_chars,nG,byte_pad
  ,len(text),mc,mc,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jB.encode()),tuple(o0),tuple(b"end"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("chunks",
  mc),("encoded_chars",encoded_chars),("length_chars",mc)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oo,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nG,"archive_pad_bytes":nG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mc,encoded_chars,nG,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"crc32":0,
  "archive_block_bytes":len(jA)+len(zero_line)+len(end_line),
  "dir_offset":len(jA),"dir_length":mc,"offsets":(len(
  jA),),"header_bytes":jA,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":r7,"xxe_alphabet":gB}
def g6(payload,line_size,ji,container_mode):
 pQ={0,10,13,61}
 if ji=="tab":
  pQ=pQ|{9}
 emitted=bytearray();oS=0;sc=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pE=len(emitted)%line_size==0
  lP=(pE and c in(32,46)and ji!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);oS+=1
  elif c in pQ or lP:
   emitted.append(61);emitted.append((c+64)%256);sc+=1
   if lP and c not in pQ:
    line_start_escapes+=1
  else:
   emitted.append(c);oS+=1
 return(bytes(emitted),oS,sc,line_start_escapes)
def bL(emitted,container_mode):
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
def oY(seq,line_size=128,og="primary",line_mode="crlf",
 ji="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gW(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,m9(v))if v else 0
 if og=="short":
  member_name="X.DAT"
 elif og=="lower":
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
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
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
  jB=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jB=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 ju=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  ju+=f" pcrc32={crc32:08x}"
 jA=jB.encode()+eol;jt=ju.encode()+eol
 emitted,oS,sc,line_start_escapes=g6(payload,
  line_size,ji,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"unescaped_bytes":8*oS,
  "escape_introducers":8*(sc-line_start_escapes),"escaped_bytes":8*(
  sc-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*oi,"footer":0 if qK else 8
  *len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   if f"size={data_bytes}"not in jB:
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   if f"crc32={crc32:08x}"not in ju:
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;ox=len(emitted)
   while ox>0:
    take=min(line_size,ox);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);ox-=take
   if pos!=len(raw):
    ok=False
   hE=b"".join(parts)
  elif not eol:
   hE=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hE=b"".join(rows)
  if hE!=emitted:
   ok=False
  h6=bL(hE,container_mode)
  if h6 is None:
   ok=False;h6=b""
  if h6!=payload:
   ok=False
  if binascii.crc32(h6)&0xFFFFFFFF!=crc32:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"yenc",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,ji,line_size,
  data_bytes,oi,len(jA),len(emitted),sc,byte_pad,len
  (text),oS,oi,len(emitted),len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("emitted_bytes",len(emitted)),("escape_count",sc),(
  "text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*sc,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+sc,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+sc,"archive_pad_bytes":sc,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(emitted),sc,
  line_start_escapes),"trailer_hex":(tuple(jt),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jA),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jA),
  "main_block":len(jA),"file_block":len(jA),"crc32":
  crc32,"archive_block_bytes":len(jA)+len(jt),
  "dir_offset":len(jA),"dir_length":oi,"offsets":(len(
  jA),),"header_bytes":jA,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pb=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pd=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def eL(payload,alphabet_mode,h5,container_mode):
 alphabet=pd if alphabet_mode=="urlsafe"else pb;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 k5=len(chars);mh=(-k5)%4
 if h5=="none"or container_mode=="padding_excluded":
  ol=0
 else:
  ol=mh
 r7=("".join(chars)+"="*ol).encode()
 return r7,k5,ol
def bn(r7,alphabet_mode):
 alphabet=pd if alphabet_mode=="urlsafe"else pb
 try:
  text=r7.decode("ascii")
 except Exception:
  return None
 rm=text.rstrip("=");ol=len(text)-len(rm)
 if ol>2 or"="in rm:
  return None
 if ol and len(text)%4:
  return None
 if len(rm)%4==1:
  return None
 if any(c not in alphabet for c in rm):
  return None
 padded=rm+"="*((-len(rm))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iX(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,ol=eL(payload,alphabet_mode,
  h5,container_mode)
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"encoded_data_chars":8*k5,
  "padding_chars":8*ol,"encoded_line_crlfs":8*len(eol)*oi,
  "footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bn(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"base64",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,len(r7),len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("padding_count",ol),(
  "text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"base64_text":text,"base64_data":payload,"base64_encoded":
  r7}
o9=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
o7=("0123456789ABCDEFGHIJKLMNOPQRSTUV");mP={0:0,1:2,2:4,3:5,4:7,5:8}
o8={0:0,2:6,4:4,5:3,7:1}
def eH(payload,alphabet_mode,h5,container_mode):
 alphabet=o7 if alphabet_mode=="hex"else o9;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mP[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 k5=len(chars);mh=(-k5)%8
 if h5=="none"or container_mode=="padding_excluded":
  ol=0
 else:
  ol=mh
 r7=("".join(chars)+"="*ol).encode()
 return r7,k5,ol
def bj(r7,alphabet_mode):
 alphabet=o7 if alphabet_mode=="hex"else o9
 try:
  text=r7.decode("ascii").upper()
 except Exception:
  return None
 rm=text.rstrip("=");ol=len(text)-len(rm)
 if"="in rm:
  return None
 rem=len(rm)%8
 if rem not in o8:
  return None
 if ol and(len(text)%8 or ol!=o8[rem]):
  return None
 if any(c not in alphabet for c in rm):
  return None
 padded=rm+"="*((-len(rm))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iT(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,ol=eH(payload,alphabet_mode,
  h5,container_mode)
 if label_mode=="lower_encoded":
  r7=r7.lower()
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"encoded_data_chars":8*k5,
  "padding_chars":8*ol,"encoded_line_crlfs":8*len(eol)*oi,
  "footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bj(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"base32",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,len(r7),len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("padding_count",ol),(
  "text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"base32_text":text,"base32_data":payload,"base32_encoded":
  r7}
_B16="0123456789ABCDEF";ke="0123456789abcdef"
def eG(payload,alphabet_mode,h5,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  r7="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  r7=" ".join(pairs)
 elif alphabet_mode=="colon":
  r7=":".join(pairs)
 elif alphabet_mode=="0x":
  r7="".join("0x"+p for p in pairs)
 else:
  r7="".join(pairs)
 raw=r7.encode()
 return raw,len(raw),0
def bh(r7,alphabet_mode):
 try:
  text=r7.decode("ascii")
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
 alphabet=ke if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def iS(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,ol=eG(payload,alphabet_mode,
  h5,container_mode)
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"encoded_data_chars":8*k5,
  "padding_chars":8*ol,"encoded_line_crlfs":8*len(eol)*oi,
  "footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bh(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"base16",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,len(r7),len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("padding_count",ol),(
  "text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"base16_text":text,"base16_data":payload,"base16_encoded":
  r7}
def eN(payload,alphabet_mode):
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
def eM(payload,alphabet_mode,h5,container_mode):
 groups=eN(payload,alphabet_mode)
 if alphabet_mode=="space":
  r7=b" ".join(groups)
 else:
  r7=b"".join(groups)
 return r7,len(r7),0
def bo(r7,alphabet_mode):
 try:
  text=r7.decode("ascii")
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
   if eN(raw,"primary")[0].decode()!=group:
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
def iY(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jB="<~";ju="~>"
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,ol=eM(payload,alphabet_mode,
  h5,container_mode)
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"encoded_data_chars":8*k5,
  "padding_chars":8*ol,"encoded_line_crlfs":8*len(eol)*oi,
  "footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bo(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"base85",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,len(r7),len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("padding_count",ol),(
  "text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"base85_text":text,"base85_data":payload,"base85_encoded":
  r7}
pa=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
iv=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
iw=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def c7(alphabet_mode):
 if alphabet_mode=="flickr":
  return iv
 if alphabet_mode=="ripple":
  return iw
 return pa
def eJ(payload,alphabet_mode,h5,container_mode):
 alpha=c7(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 j4="".join(reversed(digits));r7=alpha[0]*zeros+j4
 if alphabet_mode=="space":
  groups=[r7[i:i+8]for i in range(0,len(r7),8)];r7=" ".join(groups)
 raw=r7.encode()
 return raw,len(raw)-zeros,zeros
def bl(r7,alphabet_mode):
 try:
  text=r7.decode("ascii")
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
 alpha=c7(alphabet_mode)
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
def iV(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,ol=eJ(payload,alphabet_mode,
  h5,container_mode)
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"encoded_data_chars":8*k5,
  "padding_chars":8*ol,"encoded_line_crlfs":8*len(eol)*oi,
  "footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bl(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"base58",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,len(r7),len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("padding_count",ol),(
  "text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"base58_text":text,"base58_data":payload,"base58_encoded":
  r7}
gD=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
kh=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kg=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def c8(alphabet_mode):
 if alphabet_mode=="upper":
  return kh
 if alphabet_mode=="lower":
  return kg
 return gD
def eK(payload,alphabet_mode,h5,container_mode):
 alpha=c8(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 j4="".join(reversed(digits));r7=alpha[0]*zeros+j4
 if alphabet_mode=="space":
  groups=[r7[i:i+8]for i in range(0,len(r7),8)];r7=" ".join(groups)
 raw=r7.encode()
 return raw,len(raw)-zeros,zeros
def bm(r7,alphabet_mode):
 try:
  text=r7.decode("ascii")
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
 alpha=c8(alphabet_mode)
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
def iW(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,ol=eK(payload,alphabet_mode,
  h5,container_mode)
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"encoded_data_chars":8*k5,
  "padding_chars":8*ol,"encoded_line_crlfs":8*len(eol)*oi,
  "footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bm(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"base62",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,len(r7),len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("padding_count",ol),(
  "text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"base62_text":text,"base62_data":payload,"base62_encoded":
  r7}
kf=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def eI(payload,alphabet_mode,h5,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kf[d]for d in digits);i+=2
 lA=len(chars);ih=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kf[d]for d in digits);ih=2
 r7="".join(chars)
 if alphabet_mode=="space":
  groups=[r7[j:j+8]for j in range(0,len(r7),8)];r7=" ".join(groups)
  if groups:
   lA+=len(groups)-1
 raw=r7.encode()
 return raw,lA,ih
def bk(r7,alphabet_mode):
 try:
  text=r7.decode("ascii")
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
 if any(c not in kf for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[kf.index(c)for c in text];raw=bytearray()
 qa=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qa,3):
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
def iU(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,ol=eI(payload,alphabet_mode,
  h5,container_mode)
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"full_pair_chars":8*k5,
  "final_single_byte_chars":8*ol,"encoded_line_crlfs":8*len(eol)*
  oi,"footer":0 if qK else 8*len(ju),"footer_crlf":
  0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bk(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"base45",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,r7.count(b" "),len(jt),len
  (jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("final_single_byte_chars",
  ol),("space_chars",r7.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"base45_text":text,"space_chars":r7.count(b" "),
  "base45_data":payload,"base45_encoded":r7}
km=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def iM(payload,alphabet_mode,h5,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 ol=(-len(data))%4;padded=data+bytes(ol);chars=[]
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
  chars.extend(km[d]for d in digits)
 r7="".join(chars)
 if alphabet_mode=="space":
  groups=[r7[j:j+8]for j in range(0,len(r7),8)];r7=" ".join(groups)
 raw=r7.encode()
 return raw,len(raw),ol
def bX(r7,alphabet_mode):
 try:
  text=r7.decode("ascii")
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
 if any(c not in km for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[km.index(c)for c in text];raw=bytearray()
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
def rC(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,ol=iM(payload,alphabet_mode,
  h5,container_mode)
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"encoded_chars":8*k5,
  "encoded_line_crlfs":8*len(eol)*oi,"footer":0 if qK else 8
  *len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bX(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)<lg:
   ok=False
  if any(h6[lg:]):
   ok=False
  h6=h6[:lg]
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"z85",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,r7.count(b" "),len(jt),len
  (jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("zero_pad_bytes",ol),
  ("space_chars",r7.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"z85_text":text,"space_chars":r7.count(b" "),
  "z85_data":payload,"z85_encoded":r7}
fw=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fz(mode):
 if mode=="rev_alpha":
  return fw[::-1]
 return fw
def b3(data,mode):
 alpha=fz(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eO(payload,alphabet_mode,h5,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 r7,stats=b3(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[r7[j:j+8]for j in range(0,len(r7),8)];r7=" ".join(groups)
 raw=r7.encode()
 return raw,len(raw),stats
def bp(r7,alphabet_mode):
 try:
  text=r7.decode("ascii")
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
 alpha=fz(alphabet_mode)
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
 back=bytes(raw);again,_stats=b3(back,alphabet_mode)
 if again!=text:
  return None
 return back
def iZ(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats=eO(payload,alphabet_mode,
  h5,container_mode)
 (rP,rQ,pair_count,final_n,final_b,ol)=stats
 if line_size:
  lines=[r7[i:i+line_size]for i in range(0,len(r7),line_size)]
 else:
  lines=[r7]if r7 else[]
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=b"".join(line+eol for line in lines)
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"encoded_chars":8*k5,
  "encoded_line_crlfs":8*len(eol)*oi,"footer":0 if qK else 8
  *len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  if not eol:
   hF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oi:
    ok=False
   hF=b"".join(rows)
  if hF!=r7:
   ok=False
  h6=bp(hF,alphabet_mode)
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"base91",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),len(r7),ol,byte_pad,
  len(text),k5,oi,r7.count(b" "),len(jt),len
  (jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",len(r7)),("final_flush_chars",
  ol),("space_chars",r7.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rP),("chunk14_count",rQ),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,len(r7),ol,k5)
  ,"trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"base91_text":text,"space_chars":r7.count(b" "),
  "base91_data":payload,"base91_encoded":r7}
def iI(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=iI(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mV(data,i,cur,limit,mode):
 b=data[i];ln=iI(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def eX(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mV(data,i,len(cur),limit,mode)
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
def kE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eX(data,alphabet_mode,line_size,eol)
def dT(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nU):
   return None
  pN=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rU=row[:-1]
   else:
    rU=row
   if rU[-1:]in(b" ",b"\t"):
    return None
   pN.append(rU)
 else:
  pN=[];pos=0
  for j,ln in enumerate(nU):
   rU=body[pos:pos+ln]
   if len(rU)!=ln:
    return None
   pos+=ln
   if j<len(nU)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rU[-1:]in(b" ",b"\t"):
    return None
   pN.append(rU)
  if pos!=len(body):
   return None
 if[len(c)for c in pN]!=nU:
  return None
 text=b"".join(pN)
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
 back=bytes(out);again,_c,_s,_l=eX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sR(seq,line_size=76,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=kE(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"literal_chars":8*nW,"escaped_triplets"
  :24*nA,"literal_space_tab":8*jH,"escaped_space_tab":24*
  jj,"soft_breaks":8*ol,"soft_break_crlfs":8*len(eol)*
  ol,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qK
  else 8*len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=dT(hF,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"qp",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("soft_breaks",ol),(
  "literal_space_tab",jH),("text_bytes",len(text)),(
  "literal_count",nW),("escaped_count",nA),(
  "escaped_space_tab",jj),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"qp_text":text,"space_chars":jH,"qp_data":payload,
  "qp_encoded":r7}
kj=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
pe=set(b"!$&'()*+,;=")
def gR(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in kj:
  return True
 if mode=="subdelims"and byte in pe:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kD(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gR(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dS(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kD(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 ol=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],ol,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def iH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dS(data,alphabet_mode,line_size,eol)
def df(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nU):
   return None
  pN=rows
 else:
  pN=[];pos=0
  for ln in nU:
   rU=body[pos:pos+ln]
   if len(rU)!=ln:
    return None
   pos+=ln;pN.append(rU)
  if pos!=len(body):
   return None
 if[len(c)for c in pN]!=nU:
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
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
  elif gR(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dS(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qW(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=iH(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"literal_chars":8*nW,"percent_triplets"
  :24*nA,"line_crlfs":8*len(eol)*ol,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qK else 8*len(ju),
  "footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=df(hF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1)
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"pct",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "space_count",jH),("text_bytes",len(text)),("literal_count",
  nW),("escaped_count",nA),("plus_count",jj),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"pct_text":text,"space_chars":jH,"pct_data":
  payload,"pct_encoded":r7}
def gU(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gT(data,mode):
 offset=gU(mode)
 return"".join(chr(offset+byte)for byte in data)
def eW(data,mode):
 mapped=gT(data,mode)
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
def dg(data,mode,line_size,eol):
 raw=eW(data,mode);mapped=gT(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qM=len(mapped)-basic
 sj=raw.count(b"-");hH=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qM,sj,hH,ol,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dg(data,alphabet_mode,line_size,eol)
def cw(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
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
 offset=gU(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def os(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=gS(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"punycode_body_chars":8*(k5-
  jH),"delimiter_hyphens":8*jH,"line_crlfs":8*len(eol)*
  ol,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qK
  else 8*len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=cw(hF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"puny",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "delimiter_hyphens",jH),("text_bytes",len(text)),(
  "basic_count",nW),("nonbasic_count",nA),(
  "first_hyphen_pos",jj),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"puny_text":text,"hyphen_chars":jH,"puny_data":
  payload,"puny_encoded":r7}
def g5(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def g4(data,mode):
 offset=g5(mode)
 return"".join(chr(offset+byte)for byte in data)
rH=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def g1(ch,mode):
 if mode=="optional":
  return ch in rH
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def g3(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rH:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rH and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def e2(data,mode):
 mapped=g4(data,mode)
 if mode=="optional":
  return g3(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kI(raw,mode):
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
def dn(data,mode,line_size,eol):
 raw=e2(data,mode);mapped=g4(data,mode)
 direct=sum(1 for ch in mapped if g1(ch,mode));s7=len(mapped)-direct
 starts,terms=kI(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,s7,len(starts),starts[0]if starts else-1,ol,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def g2(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dn(data,alphabet_mode,line_size,eol)
def cC(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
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
 offset=g5(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dn(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oT(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=g2(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"utf7_body_chars":8*(k5-jH-
  mA),"shift_starts":8*jH,"shift_terminators":8*
  mA,"line_crlfs":8*len(eol)*ol,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qK else 8*len(ju),
  "footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=cC(hF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"utf7",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "shift_starts",jH),("text_bytes",len(text)),("direct_count",
  nW),("shifted_count",nA),("first_shift_pos",jj),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mA),("shift_start_positions",oH),(
  "shift_terminator_positions",rr))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"utf7_text":text,"shift_chars":jH,"utf7_data":
  payload,"utf7_encoded":r7}
def g0(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gZ(byte,mode):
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
def e1(data,mode):
 return"".join(gZ(byte,mode)for byte in data).encode("ascii")
def kH(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nK=0;i=0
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
    nK+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 m3=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-m3-u_count-nK
 return(m3,u_count,esc,first,nK,tuple(dist),other)
def dm(data,mode,line_size,eol):
 raw=e1(data,mode)
 (m3,u_count,esc,first,nK,dist,other)=kH(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(m3,u_count,esc,first,ol,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nK,
  dist,other)
 return body,encoded_chars,stats,lines
def gY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dm(data,alphabet_mode,line_size,eol)
def cB(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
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
 back=bytes(out);again,_c,_s,_l=dm(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oR(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=gY(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"backslash_chars":8*nW,"u_chars":8*
  nA,"hex_digit_chars":8*mA,"other_body_chars":8*rr,
  "line_crlfs":8*len(eol)*ol,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=cB(hF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"uesc",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("backslash_count"
  ,nW),("u_count",nA),("first_escape_pos",jj),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mA),("hex_digit_distribution",oH),(
  "other_body_chars",rr))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"uesc_text":text,"escape_chars":jH,"uesc_data":
  payload,"uesc_encoded":r7}
def gL(byte,mode):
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
def eT(data,mode):
 return"".join(gL(byte,mode)for byte in data).encode("ascii")
def fF(mode):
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
def ku(raw,mode):
 dist=[0]*16;ent=0;first= -1;nK=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fF(mode);i=0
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
     nK+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nK-semi
 return(amp,hash_count,ent,first,nK,tuple(dist),other,x_count,semi
  )
def dd(data,mode,line_size,eol):
 raw=eT(data,mode)
 (amp,hash_count,ent,first,nK,dist,other,x_count,semi)=ku(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,ol,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nK,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dd(data,alphabet_mode,line_size,eol)
def cu(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fF(mode)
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
 back=bytes(out);again,_c,_s,_l=dd(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nJ(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=gK(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,x_count,
  mq)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"ampersand_chars":8*nW,"hash_chars":8*
  nA,"x_chars":8*x_count,"hex_digit_chars":8*mA,
  "semicolon_chars":8*mq,"other_body_chars":8*rr,
  "line_crlfs":8*len(eol)*ol,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=cu(hF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"hent",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "entity_count",jH),("text_bytes",len(text)),("ampersand_count"
  ,nW),("hash_count",nA),("first_entity_pos",jj),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mA),("hex_digit_distribution",oH),(
  "other_body_chars",rr),("x_count",x_count),("semicolon_count",
  mq),("body_chars",k5))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"hent_text":text,"entity_chars":jH,"hent_data":
  payload,"hent_encoded":r7}
def iC(byte,mode):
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
def fA(data,mode):
 return"".join(iC(byte,mode)for byte in data).encode("ascii")
def gJ(mode):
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
def mR(raw,mode):
 dist=[0]*16;ent=0;first= -1;nK=0;m3=0;so=0;space=0
 pat=gJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);m3+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));so+=lead
   for c in digits:
    nK+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-m3-nK-space
 return(m3,so,ent,first,nK,tuple(dist),other,space,
  nK-so)
def dK(data,mode,line_size,eol):
 raw=fA(data,mode)
 (m3,so,ent,first,nK,dist,other,space,q7)=mR(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(m3,so,ent,first,ol,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nK,
  dist,other,space,q7)
 return body,encoded_chars,stats,lines
def iB(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dK(data,alphabet_mode,line_size,eol)
def da(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gJ(mode)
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
 back=bytes(out);again,_c,_s,_l=dK(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pR(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=iB(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,x_count,
  mq)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"backslash_chars":8*nW,
  "leading_zero_hex_digit_chars":8*nA,"other_hex_digit_chars":8*
  mq,"space_chars":8*x_count,"other_body_chars":8*rr,
  "line_crlfs":8*len(eol)*ol,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=da(hF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"css",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("backslash_count"
  ,nW),("leading_zero_hex_digit_count",nA),(
  "first_escape_pos",jj),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mA),(
  "hex_digit_distribution",oH),("other_body_chars",rr),(
  "space_count",x_count),("other_hex_digit_count",mq),(
  "body_chars",k5))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"css_text":text,"escape_chars":jH,"css_data":
  payload,"css_encoded":r7}
def kA(byte,mode):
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
def gO(data,mode):
 return"".join(kA(byte,mode)for byte in data).encode("ascii")
def iF(mode):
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
def pu(raw,mode):
 dist=[0]*16;ent=0;first= -1;nK=0;m3=0;u_count=0;brace=0;nC=0
 pat=iF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);m3+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nC+=1
   for c in digits:
    nK+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-m3-u_count-brace-nK
 return(m3,u_count,ent,first,nK,tuple(dist),other,brace,
  nC)
def eU(data,mode,line_size,eol):
 raw=gO(data,mode)
 (m3,u_count,ent,first,nK,dist,other,brace,nC)=pu(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(m3,u_count,ent,first,ol,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nK,
  dist,other,brace,nC)
 return body,encoded_chars,stats,lines
def kz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eU(data,alphabet_mode,line_size,eol)
def dQ(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=iF(mode)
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
 back=bytes(out);again,_c,_s,_l=eU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sm(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=kz(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,x_count,
  mq)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"backslash_chars":8*nW,"u_chars":8*
  nA,"brace_chars":8*x_count,"hex_digit_chars":8*mA,
  "other_body_chars":8*rr,"line_crlfs":8*len(eol)*ol,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qK else 8*
  len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=dQ(hF,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"js",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("backslash_count"
  ,nW),("u_count",nA),("first_escape_pos",jj),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mA),("hex_digit_distribution",oH),(
  "other_body_chars",rr),("brace_count",x_count),(
  "first_hex_digit_one_count",mq),("body_chars",k5))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"js_text":text,"escape_chars":jH,"js_data":payload
  ,"js_encoded":r7}
def fM(byte,mode):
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
def dZ(data,mode):
 return"".join(fM(byte,mode)for byte in data).encode("ascii")
def eZ(mode):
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
def iJ(raw,mode):
 dist=[0]*16;ent=0;first= -1;nK=0;m3=0;x_count=0;brace=0;nC=0
 pat=eZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);m3+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nC+=1
   for c in digits:
    nK+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-m3-x_count-brace-nK
 return(m3,x_count,ent,first,nK,tuple(dist),other,brace,
  nC)
def cy(data,mode,line_size,eol):
 raw=dZ(data,mode)
 (m3,x_count,ent,first,nK,dist,other,brace,nC)=iJ(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(m3,x_count,ent,first,ol,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nK,
  dist,other,brace,nC)
 return body,encoded_chars,stats,lines
def fL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cy(data,alphabet_mode,line_size,eol)
def ce(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eZ(mode)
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
 back=bytes(out);again,_c,_s,_l=cy(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mn(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=fL(payload,alphabet_mode,
  line_size,eol)
 (nW,nA,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,x_count,
  mq)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"backslash_chars":8*nW,"x_chars":8*
  nA,"brace_chars":8*x_count,"hex_digit_chars":8*mA,
  "other_body_chars":8*rr,"line_crlfs":8*len(eol)*ol,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qK else 8*
  len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=ce(hF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"regex",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("backslash_count"
  ,nW),("x_count",nA),("first_escape_pos",jj),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mA),("hex_digit_distribution",oH),(
  "other_body_chars",rr),("brace_count",x_count),(
  "first_hex_digit_one_count",mq),("body_chars",k5))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"regex_text":text,"escape_chars":jH,"regex_data":
  payload,"regex_encoded":r7}
eC={}
def rF(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gC(packed_bytes,n,coder="lzma2",og="identifiers",bcj
 =False,jl=False,files=1,folders=None,f6=None,
 hI=None):
 if folders is None:
  folders=1;f6=[packed_bytes];hI=[n]
 pack=(1+rF(0)+rF(folders)+1+sum(rF(x)for x in
  f6)+1+1+4*folders+1)
 if coder=="lzma1":
  ht=1+3+rF(5)+5
 elif coder=="copy":
  ht=1+1
 else:
  ht=1+1+rF(1)+1
 if bcj:
  ht+=1+4
 unpack=(1+1+rF(folders)+1+folders*(rF(2 if bcj else 1)+
  ht)+1+sum(rF(x)for x in hI)+(rF(n)if bcj
  else 0)+1+1+4*folders+1)
 if og=="none":
  name_prop=0;name_bytes=0
 elif og=="x":
  name_bytes=4;name_prop=1+rF(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rF(1+24*files)+1+24*files
 lt=(1+rF(files)+name_prop+(32 if jl else 0)+1)
 total=1+1+pack+unpack+1+lt+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":lt,
  "name_bytes":name_bytes,"name_prop":name_prop}
def j1(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,j8=False,q4=4,coder="lzma2",
 container_mode="primary",og="identifiers",solid=None,bcj=False,
 jl=False):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 wlit=max(1,m9(v))if v else 0
 ns=chunk_size if coder=="lzma2"else max(1,n)
 kX=[seq[i:i+ns]for i in range(0,n,ns)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dE=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;ek=0;h4=0
 packed_bits=0;k4=0;decoded=[];ok=True;f6=[]
 for ci,chunk in enumerate(kX):
  base=ci*ns;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;jz=0;counts["uncompressed_chunk"]+=1
   k4+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    k4))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;h4+=pad;packed_bits+=payload+pad
   f6.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,jz,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=kC(chunk,i,window,max_len,overlap,j8)
   hD=ell<min_match
   if lazy and not hD and i+1<m:
    p2,_dn=kC(chunk,i+1,window,max_len,overlap,j8)
    if p2>=ell+1:
     hD=True
   if hD:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if q4>0 else[];tokens=[];mB=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qm=m9(ell)
    if q4>0 and arg in ring:
     slot=ring.index(arg);charge=4+qm;tkind="rep_match"
    else:
     slot= -1;charge=20+qm;tkind="explicit_match"
    if q4>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[q4:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mB+=charge
  if coder=="lzma1":
   choice="lzma";jz=0;payload=mB+32;pad=(-payload)%8;s4=0
   reset="lzma1"
  else:
   hU=mB+32;qA=(-hU)%8;fu=m*wlit
   mE=(-fu)%8
   if 48+hU+qA<=24+fu+mE:
    choice="lzma"
   else:
    choice="uncompressed"
   s4=(24+fu+mE-(48+hU+qA))
   if choice=="lzma":
    jz=48;payload=hU;pad=qA;reset="dict+state+props"
   else:
    jz=24;payload=fu;pad=mE;reset="uncompressed"
    s4= -s4
  chunk_headers+=jz;h4+=pad;packed_bits+=jz+payload+pad
  f6.append((jz+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jz,payload,pad,s4))
  if choice=="lzma":
   dE+=mB;ek+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    k4+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,k4))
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
   uncomp_bits+=payload;k4+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    k4))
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
 if solid=="nonsolid"and len(kX)>1:
  end_control=8*len(kX)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gC(packed_bytes,n,coder=coder,og=og,bcj=
   bcj,jl=jl,files=files,folders=len(kX)or 1,
   f6=f6 or[0],hI=[len(c)for c in
   kX]or[0])
 else:
  meta=gC(packed_bytes,n,coder=coder,og=og,bcj=
   bcj,jl=jl,files=files)
 signature=256;gg=8*meta["bytes"]
 if container_mode=="encoded_header":
  sg=meta["bytes"];f9=24+8*sg+8
  enc=gC(f9//8,sg);nw=1+enc["pack"]+enc["unpack"]+1
  gg=8*nw+f9
  meta=dict(meta,bytes=nw,encoded_header_packed=f9)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gg=0
 elif container_mode=="no_container":
  signature=0;gg=0
 gv=dE+uncomp_bits
 split={"signature":signature,"metadata":gg,"chunk_headers":
  chunk_headers,"tokens":gv,"end_marker":ek,
  "padding":h4,"end_control":end_control}
 total=sum(split.values());payload=gv+ek;header=total-payload
 fixed=total-gv
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kX),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eC={}
def fO(byte,mode):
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
def d0(data,mode):
 return"".join(fO(byte,mode)for byte in data).encode("ascii")
def e0(mode):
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
def iK(raw,mode):
 dist=[0]*16;ent=0;first= -1;nK=0;dollar=0;quote=0;m3=0;u_count=0
 zero=0;one=0;pat=e0(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);m3+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nK+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-m3-u_count-zero-one-nK
 return(dollar,quote,m3,u_count,zero,one,ent,first,nK,tuple
  (dist),other)
def cz(data,mode,line_size,eol):
 raw=d0(data,mode)
 (dollar,quote,m3,u_count,zero,one,ent,first,nK,dist,other)\
  =iK(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,m3,u_count,zero,one,ent,first,ol,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nK,dist,other)
 return body,encoded_chars,stats,lines
def fN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cz(data,alphabet_mode,line_size,eol)
def cf(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e0(mode)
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
 back=bytes(out);again,_c,_s,_l=cz(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ms(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=fN(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nW,u_count,zero_count,one_count,
  jH,jj,ol,kr,max_line_len,mean_line_len
  ,mA,oH,rr)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nW,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mA,"other_body_chars":8*rr,"line_crlfs":8*len(eol)*
  ol,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qK
  else 8*len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=cf(hF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"shell",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nW)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jj),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mA),(
  "hex_digit_distribution",oH),("other_body_chars",rr),(
  "body_chars",k5))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"shell_text":text,"escape_chars":jH,"shell_data":
  payload,"shell_encoded":r7}
gF=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fJ(byte,mode):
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
def dR(data,mode):
 return"".join(fJ(byte,mode)for byte in data).encode("ascii")
def eV(mode):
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
def iG(raw,mode):
 mf=mode in gF;dist=[0]*(8 if mf else 16);ent=0;first= -1
 dollar=0;quote=0;m3=0;u_count=0;x_count=0;jM=0;nK=0
 pat=eV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);m3+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mf:
    jM+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nK+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-m3-u_count-x_count-jM-nK
 return(dollar,quote,m3,u_count,x_count,jM,ent,first,
  nK,tuple(dist),other)
def cv(data,mode,line_size,eol):
 raw=dR(data,mode)
 (dollar,quote,m3,u_count,x_count,jM,ent,first,nK,
  dist,other)=iG(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fJ(byte,mode).encode("ascii")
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
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,m3,u_count,x_count,jM,ent,first,
  ol,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nK,dist,other)
 return body,encoded_chars,stats,lines
def fI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cv(data,alphabet_mode,line_size,eol)
def b8(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eV(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gF:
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
 back=bytes(out);again,_c,_s,_l=cv(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def me(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=fI(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nW,u_count,x_count,octal_digit_count,
  jH,jj,ol,kr,max_line_len,mean_line_len
  ,mA,oH,rr)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nW,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mA,"other_body_chars":8*rr,"line_crlfs":8*len(eol)*
  ol,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qK
  else 8*len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=b8(hF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"octal",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nW)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jj),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mA),("digit_distribution",oH),("other_body_chars",
  rr),("body_chars",k5))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"octal_text":text,"escape_chars":jH,"octal_data":
  payload,"octal_encoded":r7}
c6=("octalesc",)
def iE(byte,mode):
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
def fG(data,mode):
 return"".join(iE(byte,mode)for byte in data).encode("ascii")
def gM(mode):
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
def mT(raw,mode):
 mf=mode in c6;dist=[0]*(8 if mf else 16);ent=0
 first= -1;dollar=0;quote=0;m3=0;u_count=0;x_count=0;jM=0;nK=0
 pat=gM(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);m3+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mf:
    jM+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nK+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-m3-u_count-x_count-jM-nK
 return(dollar,quote,m3,u_count,x_count,jM,ent,first,
  nK,tuple(dist),other)
def dO(data,mode,line_size,eol):
 raw=fG(data,mode)
 (dollar,quote,m3,u_count,x_count,jM,ent,first,nK,
  dist,other)=mT(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=iE(byte,mode).encode("ascii")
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
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,m3,u_count,x_count,jM,ent,first,
  ol,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nK,dist,other)
 return body,encoded_chars,stats,lines
def iD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dO(data,alphabet_mode,line_size,eol)
def de(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gM(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in c6:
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
 back=bytes(out);again,_c,_s,_l=dO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qd(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=iD(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nW,u_count,x_count,octal_digit_count,
  jH,jj,ol,kr,max_line_len,mean_line_len
  ,mA,oH,rr)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nW,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mA,"other_body_chars":8*rr,"line_crlfs":8*len(eol)*
  ol,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qK
  else 8*len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=de(hF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"hex",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nW)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jj),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mA),("digit_distribution",oH),("other_body_chars",
  rr),("body_chars",k5))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"hex_text":text,"escape_chars":jH,"hex_data":
  payload,"hex_encoded":r7}
fx=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bO=("octalesc",)
def eR(byte,mode):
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
def c9(data,mode):
 return"".join(eR(byte,mode)for byte in data).encode("ascii")
def dI(mode):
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
def eP(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gH(raw,mode):
 i3=mode in fx;mf=mode in bO
 if i3:
  dist=[0]*2
 elif mf:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;m3=0;zero_count=0;x_count=0
 jM=0;nK=0;hl=0;pat=dI(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eP(m,mode);b_count+=token.count(98)
   m3+=token.count(92);x_count+=token.count(120)
   if i3:
    hl+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mf:
    jM+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nK+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-m3-zero_count-x_count-jM\
  -nK
 return(b_count,one_count,m3,zero_count,x_count,jM,ent,
  first,nK,tuple(dist),other,hl)
def b4(data,mode,line_size,eol):
 raw=c9(data,mode)
 (b_count,one_count,m3,zero_count,x_count,jM,ent,first,
  nK,dist,other,hl)=gH(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eR(byte,mode).encode("ascii")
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
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,m3,zero_count,x_count,jM,ent,
  first,ol,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nK,dist,other,hl)
 return body,encoded_chars,stats,lines
def eQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b4(data,alphabet_mode,line_size,eol)
def bQ(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dI(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eP(m,mode)
   if mode in fx:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bO:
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
 back=bytes(out);again,_c,_s,_l=b4(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def i2(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=eQ(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nW,zero_count,x_count,octal_digit_count,
  jH,jj,ol,kr,max_line_len,mean_line_len
  ,mA,oH,rr,binary_digit_count)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nW,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mA,"other_body_chars":8*rr,
  "line_crlfs":8*len(eol)*ol,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qK else 8*len(ju),"footer_crlf":0 if
  qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=bQ(hF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"binary",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nW),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jj),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mA),(
  "digit_distribution",oH),("other_body_chars",rr),(
  "body_chars",k5),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"binary_text":text,"escape_chars":jH,"binary_data"
  :payload,"binary_encoded":r7}
ey=("primary","boundary","check","minimal","chrprint")
by=("primary","boundary","check","minimal","chrprint",
 "dent")
bs=("binesc",);bz=("octalesc",)
def dN(byte,mode):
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
def cr(data,mode):
 return"".join(dN(byte,mode)for byte in data).encode("ascii"
  )
def db(mode):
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
def dL(m,mode):
 return m.group(1)
def fB(raw,mode):
 hz=mode in by;i3=mode in bs
 mf=mode in bz
 if hz:
  dist=[0]*10
 elif i3:
  dist=[0]*2
 elif mf:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;m3=0;binary_digit_count=0
 x_count=0;jM=0;nK=0;pat=db(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dL(m,mode);d_count+=token.count(100)
   m3+=token.count(92);x_count+=token.count(120)
   if hz:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif i3:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mf:
    jM+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nK+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-m3-binary_digit_count-x_count\
  -jM-nK
 total_digit_count=decimal_digit_count+binary_digit_count+jM+nK
 return(d_count,decimal_digit_count,m3,binary_digit_count,x_count,
  jM,ent,first,nK,tuple(dist),other,total_digit_count)
def bR(data,mode,line_size,eol):
 raw=cr(data,mode)
 (d_count,decimal_digit_count,m3,binary_digit_count,x_count,
  jM,ent,first,nK,dist,other,total_digit_count)=fB(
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
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,m3,binary_digit_count,x_count,
  jM,ent,first,ol,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nK,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bR(data,alphabet_mode,line_size,eol)
def bE(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=db(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dL(m,mode)
   if mode in ey:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bs:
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
 back=bytes(out);again,_c,_s,_l=bR(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hy(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=dM(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nW,binary_digit_count,x_count,
  octal_digit_count,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,
  total_digit_count)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nW,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mA,"other_body_chars":8*
  rr,"line_crlfs":8*len(eol)*ol,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qK else 8*len(ju),
  "footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=bE(hF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"decimal",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nW),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jj),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mA),("digit_distribution",
  oH),("other_body_chars",rr),("body_chars",k5),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"decimal_text":text,"escape_chars":jH,
  "decimal_data":payload,"decimal_encoded":r7}
eF=("primary","boundary","check","minimal","chrprint")
bC=("primary","boundary","check","minimal","chrprint")
bg=("descesc","dent");bu=("binesc",)
bD=("octalesc",)
def d4(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dk(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def d6(byte,mode):
 if mode=="minimal":
  return"\\t"+dk(byte)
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
  return"\\t"+d4(byte)
 return"\\t"+d4(byte)
def cA(data,mode):
 return"".join(d6(byte,mode)for byte in data).encode("ascii"
  )
def dl(mode):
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
def cg(m,mode):
 return m.group(1)
def fQ(raw,mode):
 io=mode in bC
 hz=mode in bg
 i3=mode in bu;mf=mode in bD
 if io:
  dist=[0]*3
 elif hz:
  dist=[0]*10
 elif i3:
  dist=[0]*2
 elif mf:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;m3=0;decimal_digit_count=0
 x_count=0;jM=0;nK=0;pat=dl(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cg(m,mode)
   t_count+=token.count(116);m3+=token.count(92);x_count+=token.count(120)
   if io:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hz:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif i3:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mf:
    jM+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nK+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-m3-decimal_digit_count\
  -x_count-jM-nK
 total_digit_count=ternary_digit_count+decimal_digit_count+jM+nK
 return(t_count,ternary_digit_count,m3,decimal_digit_count,x_count
  ,jM,ent,first,nK,tuple(dist),other,total_digit_count)
def bW(data,mode,line_size,eol):
 raw=cA(data,mode)
 (t_count,ternary_digit_count,m3,decimal_digit_count,x_count,
  jM,ent,first,nK,dist,other,total_digit_count)=fQ(
  raw,mode)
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
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,m3,decimal_digit_count,x_count
  ,jM,ent,first,ol,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nK,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def d5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bW(data,alphabet_mode,line_size,eol)
def bK(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dl(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cg(m,mode)
   if mode in eF:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bu:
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
def im(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=d5(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nW,decimal_digit_count,x_count,
  octal_digit_count,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,
  total_digit_count)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nW,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mA,"other_body_chars":8*
  rr,"line_crlfs":8*len(eol)*ol,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qK else 8*len(ju),
  "footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=bK(hF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"ternary",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nW),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jj),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mA),("digit_distribution",
  oH),("other_body_chars",rr),("body_chars",k5),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"ternary_text":text,"escape_chars":jH,
  "ternary_data":payload,"ternary_encoded":r7}
cq=("primary","boundary","check","minimal","chrprint")
a8=("primary","boundary","check","minimal",
 "chrprint")
a3=("ternesc",);a2=("descesc","dent")
a6=("binesc",);a9=("octalesc",)
def b9(byte):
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
def aY(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cb(byte,mode):
 if mode=="minimal":
  return"\\q"+bT(byte)
 if mode=="ternesc":
  return"\\t"+aY(byte)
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
  return"\\q"+b9(byte)
 return"\\q"+b9(byte)
def bI(data,mode):
 return"".join(cb(byte,mode)for byte in data).encode(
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
def dh(raw,mode):
 es=mode in a8
 io=mode in a3
 hz=mode in a2
 i3=mode in a6
 mf=mode in a9
 if es:
  dist=[0]*4
 elif io:
  dist=[0]*3
 elif hz:
  dist=[0]*10
 elif i3:
  dist=[0]*2
 elif mf:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;m3=0;ternary_digit_count=0
 x_count=0;jM=0;nK=0;pat=bU(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bx(m,mode)
   q_count+=token.count(113);m3+=token.count(92);x_count+=token.count(120)
   if es:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif io:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hz:
    for c in digits:
     dist[c-48]+=1
   elif i3:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mf:
    jM+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nK+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-m3-ternary_digit_count\
  -x_count-jM-nK
 total_digit_count=quaternary_digit_count+ternary_digit_count+jM\
  +nK
 return(q_count,quaternary_digit_count,m3,ternary_digit_count,
  x_count,jM,ent,first,nK,tuple(dist),other,
  total_digit_count)
def br(data,mode,line_size,eol):
 raw=bI(data,mode)
 (q_count,quaternary_digit_count,m3,ternary_digit_count,x_count,
  jM,ent,first,nK,dist,other,total_digit_count)=dh(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cb(byte,mode).encode("ascii")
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
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,m3,ternary_digit_count,
  x_count,jM,ent,first,ol,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nK,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def ca(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return br(data,alphabet_mode,line_size,eol)
def bb(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bU(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bx(m,mode)
   if mode in cq:
    value=int(digits,4)
   elif mode in a3:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a6:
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
 back=bytes(out);again,_c,_s,_l=br(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def er(seq,line_size=64,alphabet_mode="primary",h5
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=ca(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nW,ternary_digit_count,x_count,
  octal_digit_count,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,
  total_digit_count)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nW,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mA,
  "other_body_chars":8*rr,"line_crlfs":8*len(eol)*ol,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qK else 8*
  len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=bb(hF,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"quaternary",data_mode,n,8*len(jA),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nW),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jj),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mA),("digit_distribution",
  oH),("other_body_chars",rr),("body_chars",k5),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"quaternary_text":text,"escape_chars":jH,
  "quaternary_data":payload,"quaternary_encoded":r7}
eD=("primary","boundary","check","minimal","chrprint")
bA=("primary","boundary","check","minimal","chrprint")
a4=("quatesc",);bf=("ternesc",)
be=("descesc","dent");bt=("binesc",)
bB=("octalesc",)
def dU(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def di(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aZ(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bc(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dW(byte,mode):
 if mode=="minimal":
  return"\\5"+di(byte)
 if mode=="quatesc":
  return"\\q"+aZ(byte)
 if mode=="ternesc":
  return"\\t"+bc(byte)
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
  return"\\5"+dU(byte)
 return"\\5"+dU(byte)
def cx(data,mode):
 return"".join(dW(byte,mode)for byte in data).encode("ascii"
  )
def dj(mode):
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
def cd(m,mode):
 return m.group(1)
def fK(raw,mode):
 ia=mode in bA
 es=mode in a4
 io=mode in bf
 hz=mode in be
 i3=mode in bt;mf=mode in bB
 if ia:
  dist=[0]*5
 elif es:
  dist=[0]*4
 elif io:
  dist=[0]*3
 elif hz:
  dist=[0]*10
 elif i3:
  dist=[0]*2
 elif mf:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;m3=0
 quaternary_digit_count=0;x_count=0;jM=0;nK=0
 pat=dj(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cd(m,mode)
   if ia:
    five_count+=token.count(53)
   m3+=token.count(92);x_count+=token.count(120)
   if ia:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif es:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif io:
    for c in digits:
     dist[c-48]+=1
   elif hz:
    for c in digits:
     dist[c-48]+=1
   elif i3:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mf:
    jM+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nK+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-m3-quaternary_digit_count\
  -x_count-jM-nK
 total_digit_count=senary_digit_count+quaternary_digit_count+jM+nK
 return(five_count,senary_digit_count,m3,quaternary_digit_count,
  x_count,jM,ent,first,nK,tuple(dist),other,
  total_digit_count)
def bV(data,mode,line_size,eol):
 raw=cx(data,mode)
 (five_count,senary_digit_count,m3,quaternary_digit_count,x_count,
  jM,ent,first,nK,dist,other,total_digit_count)=fK(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dW(byte,mode).encode("ascii")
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
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,m3,quaternary_digit_count,
  x_count,jM,ent,first,ol,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nK,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bV(data,alphabet_mode,line_size,eol)
def bJ(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dj(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cd(m,mode)
   if mode in eD:
    value=int(digits,5)
   elif mode in a4:
    value=int(digits,4)
   elif mode in bf:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bt:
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
def h9(seq,line_size=64,alphabet_mode="primary",h5=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=dV(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nW,quaternary_digit_count,x_count,
  octal_digit_count,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,
  total_digit_count)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nW,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mA,
  "other_body_chars":8*rr,"line_crlfs":8*len(eol)*ol,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qK else 8*
  len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=bJ(hF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"quinary",data_mode,n,8*len(jA),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nW),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jj),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mA),("digit_distribution",oH),("other_body_chars",
  rr),("body_chars",k5),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"quinary_text":text,"escape_chars":jH,
  "quinary_data":payload,"quinary_encoded":r7}
bP=("primary","boundary","check","minimal","chrprint")
a0=("primary","boundary","check","minimal",
 "chrprint")
ap=("hexaicosesc",)
af=("pentaicosesc",)
ab=("icositetresc",)
ae=("icositriesc",)
aq=("icosididesc",)
ar=("icosihenesc",)
aQ=("icosaesc",)
an=("enneaesc",)
az=("octaesc",)
ao=("heptaesc",)
ay=("hexaesc",)
at=("pentaesc",)
au=("tetraesc",)
aH=("triesc",);aF=("duoesc",)
aL=("unesc",);aW=("nonesc",)
aK=("octesc",);aG=("septesc",)
aX=("senesc",);aR=("quinesc",)
aA=("quatesc",);aS=("ternesc",)
aP=("descesc","dent");aV=("binesc",)
a1=("octalesc",)
def bF(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQ"[v%27]);v//=27
 return"".join(reversed(out))
def bv(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJKLMNOPQ"[v%27]);v//=27
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(2):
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
def aj(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def ak(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def aM(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def aw(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def ah(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def al(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def am(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def aE(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def aB(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def aJ(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aT(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aI(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def aD(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aU(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aN(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ax(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aO(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bH(byte,mode):
 if mode=="minimal":
  return"\\a"+bv(byte)
 if mode=="hexaicosesc":
  return"\\z"+ai(byte)
 if mode=="pentaicosesc":
  return"\\y"+ad(byte)
 if mode=="icositetresc":
  return"\\k"+aa(byte)
 if mode=="icositriesc":
  return"\\g"+ac(byte)
 if mode=="icosididesc":
  return"\\v"+aj(byte)
 if mode=="icosihenesc":
  return"\\w"+ak(byte)
 if mode=="icosaesc":
  return"\\i"+aM(byte)
 if mode=="enneaesc":
  return"\\n"+ag(byte)
 if mode=="octaesc":
  return"\\o"+aw(byte)
 if mode=="heptaesc":
  return"\\e"+ah(byte)
 if mode=="hexaesc":
  return"\\h"+av(byte)
 if mode=="pentaesc":
  return"\\p"+al(byte)
 if mode=="tetraesc":
  return"\\q"+am(byte)
 if mode=="triesc":
  return"\\t"+aE(byte)
 if mode=="duoesc":
  return"\\d"+aB(byte)
 if mode=="unesc":
  return"\\u"+aJ(byte)
 if mode=="nonesc":
  return"\\9"+aT(byte)
 if mode=="octesc":
  return"\\8"+aI(byte)
 if mode=="septesc":
  return"\\7"+aD(byte)
 if mode=="senesc":
  return"\\6"+aU(byte)
 if mode=="quinesc":
  return"\\5"+aN(byte)
 if mode=="quatesc":
  return"\\q"+ax(byte)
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
  return"\\a"+bF(byte)
 return"\\a"+bF(byte)
def bq(data,mode):
 return"".join(bH(byte,mode)for byte in data).encode(
  "ascii")
def bw(mode):
 if mode=="minimal":
  return re.compile(
   rb"\\a(0|[1-9ABCDEFGHIJKLMNOPQ][0-9ABCDEFGHIJKLMNOPQ]{0,1})")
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
 return re.compile(rb"\\a([0-9ABCDEFGHIJKLMNOPQ]{2})")
def ba(m,mode):
 return m.group(1)
def b7(raw,mode):
 cR=mode in a0
 du=mode in ap
 cY=mode in af
 b2=mode in ab
 cV=mode in ae
 dw=mode in aq
 dx=mode in ar
 hM=mode in aQ
 dp=mode in an
 eo=mode in az
 dr=mode in ao
 em=mode in ay
 dA=mode in at
 dD=mode in au
 fq=mode in aH
 fb=mode in aF
 gy=mode in aL
 jL=mode in aW
 gi=mode in aK
 fn=mode in aG
 jY=mode in aX
 ia=mode in aR
 es=mode in aA
 io=mode in aS
 hz=mode in aP
 i3=mode in aV
 mf=mode in a1
 if cR:
  dist=[0]*27
 elif du:
  dist=[0]*26
 elif cY:
  dist=[0]*25
 elif b2:
  dist=[0]*24
 elif cV:
  dist=[0]*23
 elif dw:
  dist=[0]*22
 elif dx:
  dist=[0]*21
 elif hM:
  dist=[0]*20
 elif dp:
  dist=[0]*19
 elif eo:
  dist=[0]*18
 elif dr:
  dist=[0]*17
 elif em:
  dist=[0]*16
 elif dA:
  dist=[0]*15
 elif dD:
  dist=[0]*14
 elif fq:
  dist=[0]*13
 elif fb:
  dist=[0]*12
 elif gy:
  dist=[0]*11
 elif jL:
  dist=[0]*9
 elif gi:
  dist=[0]*8
 elif fn:
  dist=[0]*7
 elif jY:
  dist=[0]*6
 elif ia:
  dist=[0]*5
 elif es:
  dist=[0]*4
 elif io:
  dist=[0]*3
 elif hz:
  dist=[0]*10
 elif i3:
  dist=[0]*2
 elif mf:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;a_count=0;heptaicosary_digit_count=0;m3=0
 hexaicosary_digit_count=0;x_count=0;jM=0;nK=0
 pat=bw(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ba(m,mode)
   if cR:
    a_count+=token.count(97)
   m3+=token.count(92);x_count+=token.count(120)
   if cR:
    heptaicosary_digit_count+=len(digits)
    for c in digits:
     dist[26 if c==81 else 25 if c==80 else 24 if c==79 else 23 if c==78
      else 22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif du:
    hexaicosary_digit_count+=len(digits)
    for c in digits:
     dist[25 if c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77
      else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif cY:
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
   elif cV:
    for c in digits:
     dist[22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dw:
    for c in digits:
     dist[21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dx:
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif hM:
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dp:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif eo:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dr:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif em:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dA:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dD:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif fq:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif fb:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif gy:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif jL:
    for c in digits:
     dist[c-48]+=1
   elif gi:
    for c in digits:
     dist[c-48]+=1
   elif fn:
    for c in digits:
     dist[c-48]+=1
   elif jY:
    for c in digits:
     dist[c-48]+=1
   elif ia:
    for c in digits:
     dist[c-48]+=1
   elif es:
    for c in digits:
     dist[c-48]+=1
   elif io:
    for c in digits:
     dist[c-48]+=1
   elif hz:
    for c in digits:
     dist[c-48]+=1
   elif i3:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mf:
    jM+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nK+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-a_count-heptaicosary_digit_count-m3-hexaicosary_digit_count\
  -x_count-jM-nK
 total_digit_count=heptaicosary_digit_count+hexaicosary_digit_count+jM\
  +nK
 return(a_count,heptaicosary_digit_count,m3,
  hexaicosary_digit_count,x_count,jM,ent,first,nK,tuple(
  dist),other,total_digit_count)
def a7(data,mode,line_size,eol):
 raw=bq(data,mode)
 (a_count,heptaicosary_digit_count,m3,hexaicosary_digit_count,
  x_count,jM,ent,first,nK,dist,other,total_digit_count)=b7(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bH(byte,mode).encode("ascii")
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
 ol=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(a_count,heptaicosary_digit_count,m3,
  hexaicosary_digit_count,x_count,jM,ent,first,ol,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nK,dist,other,total_digit_count)
 return body,encoded_chars,stats,lines
def bG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a7(data,alphabet_mode,line_size,eol)
def a5(body,mode,line_size,eol,nU):
 if not body:
  return b""if not nU else None
 pN=[];pos=0
 for idx,ln in enumerate(nU):
  rU=body[pos:pos+ln]
  if len(rU)!=ln:
   return None
  pos+=ln;pN.append(rU)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pN:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pN)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bw(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ba(m,mode)
   if mode in bP:
    value=int(digits,27)
   elif mode in ap:
    value=int(digits,26)
   elif mode in af:
    value=int(digits,25)
   elif mode in ab:
    value=int(digits,24)
   elif mode in ae:
    value=int(digits,23)
   elif mode in aq:
    value=int(digits,22)
   elif mode in ar:
    value=int(digits,21)
   elif mode in aQ:
    value=int(digits,20)
   elif mode in an:
    value=int(digits,19)
   elif mode in az:
    value=int(digits,18)
   elif mode in ao:
    value=int(digits,17)
   elif mode in ay:
    value=int(digits,16)
   elif mode in at:
    value=int(digits,15)
   elif mode in au:
    value=int(digits,14)
   elif mode in aH:
    value=int(digits,13)
   elif mode in aF:
    value=int(digits,12)
   elif mode in aL:
    value=int(digits,11)
   elif mode in aW:
    value=int(digits,9)
   elif mode in aK:
    value=int(digits,8)
   elif mode in aG:
    value=int(digits,7)
   elif mode in aX:
    value=int(digits,6)
   elif mode in aR:
    value=int(digits,5)
   elif mode in aA:
    value=int(digits,4)
   elif mode in aS:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aV:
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
 back=bytes(out);again,_c,_s,_l=a7(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def cQ(seq,line_size=64,alphabet_mode="primary",
 h5="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gW(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,m9(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oK=(data_bits+7)//8;data_bytes=dict_bytes+oK
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oK*8-data_bits)).to_bytes(oK,"big")if oK else b""
  else:
   sym=bytes(oK)
  payload=dictionary+sym;byte_pad=oK*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jB=(f"-----begin {member_name}-----")
  ju=(f"-----end {member_name}-----")
 else:
  jB=(f"-----BEGIN {member_name}-----")
  ju=(f"-----END {member_name}-----")
 jA=jB.encode()+eol;jt=ju.encode()+eol
 r7,k5,stats,lines=bG(payload,
  alphabet_mode,line_size,eol)
 (a_count,heptaicosary_digit_count,nW,hexaicosary_digit_count,
  x_count,octal_digit_count,jH,jj,ol,kr,
  max_line_len,mean_line_len,mA,oH,rr,
  total_digit_count)=stats
 oi=len(lines)
 qK=container_mode in("no_header_footer","header_footer_excluded")
 ly=b""if qK else jA
 lz=b""if qK else jt;body=r7+(eol if lines else b"")
 text=ly+body+lz
 split={"header":0 if qK else 8*len(jB),"header_crlf":0 if
  qK else 8*len(eol),"a_chars":8*a_count,"heptaicosary_digit_chars"
  :8*heptaicosary_digit_count,"backslash_chars":8*nW,
  "hexaicosary_digit_chars":8*hexaicosary_digit_count,"x_chars":8*x_count
  ,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mA
  ,"other_body_chars":8*rr,"line_crlfs":8*len(eol)*ol,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qK else 8*
  len(ju),"footer_crlf":0 if qK else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 h7=data_bits;jz=total-h7;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qK:
   if not raw.startswith(jA):
    ok=False
   raw=raw[len(jA):]
   if not raw.endswith(jt):
    ok=False
   raw=raw[:len(raw)-len(jt)]if jt else raw
  hF=raw
  if hF!=body:
   ok=False
  h6=a5(hF,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if h6 is None:
   ok=False;h6=b""
  lg=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(h6)!=lg:
   ok=False
  if alphabet_mode=="check":
   if len(h6)<4:
    ok=False;h6=b""
   else:
    body,chk=(h6[:-4],h6[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    h6=body
  if h6!=payload:
   ok=False
  if len(h6)!=data_bytes:
   ok=False
  fork=h6
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fp=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fp-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];k4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;k4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,k4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jz/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jz\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oo=((0,n,"icosididary",data_mode,n,8*len(jA),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jB,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oi,len(jA),k5,ol,byte_pad,len
  (text),k5,oi,jH,len(jt),len(
  jt),len(text),line_size,data_mode,len(jA),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jB.encode()),tuple(ju.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jA)),("data_bytes",data_bytes),("lines",
  oi),("encoded_chars",k5),("line_breaks",ol),(
  "escape_count",jH),("text_bytes",len(text)),("a_count",a_count
  ),("heptaicosary_digit_count",heptaicosary_digit_count),(
  "backslase_count",nW),("hexaicosary_digit_count",
  hexaicosary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jj),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mA),("digit_distribution",oH),("other_body_chars",
  rr),("body_chars",k5),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jz,"preamble":jz,
  "payload":h7,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oo,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ol,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jz,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ol,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ol,"archive_pad_bytes":ol,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oi,k5,ol,k5),
  "trailer_hex":(tuple(jt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jA),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jA),"main_block":len
  (jA),"file_block":len(jA),"archive_block_bytes":len(
  jA)+len(jt),"dir_offset":len(jA),
  "dir_length":oi,"offsets":(len(jA),),"header_bytes":
  jA,"heptaicosary_text":text,"escape_chars":jH,
  "heptaicosary_data":payload,"heptaicosary_encoded":r7}
def bM(ids):
 key=tuple(ids)
 if key in eC:
  return eC[key]
 result=aC(list(ids));eC[key]=result
 return result
def aC(ids):
 freq=jv(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dB(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cQ(ids)
 cS=float(cQ(ids,alphabet_mode=
  "hexaicosesc")["total"])
 co=float(cQ(ids,alphabet_mode=
  "pentaicosesc")["total"])
 bN=float(cQ(ids,alphabet_mode=
  "icositetresc")["total"])
 cn=float(cQ(ids,alphabet_mode=
  "icositriesc")["total"])
 cT=float(cQ(ids,alphabet_mode=
  "icosididesc")["total"])
 cU=float(cQ(ids,alphabet_mode=
  "icosihenesc")["total"])
 ga=float(cQ(ids,alphabet_mode="icosaesc")[
  "total"])
 cI=float(cQ(ids,alphabet_mode="enneaesc")[
  "total"])
 dz=float(cQ(ids,alphabet_mode="octaesc")[
  "total"])
 cP=float(cQ(ids,alphabet_mode="heptaesc")[
  "total"])
 dt=float(cQ(ids,alphabet_mode="hexaesc")[
  "total"])
 cX=float(cQ(ids,alphabet_mode="pentaesc")[
  "total"])
 c4=float(cQ(ids,alphabet_mode="tetraesc")[
  "total"])
 eu=float(cQ(ids,alphabet_mode="triesc")[
  "total"])
 ef=float(cQ(ids,alphabet_mode="duoesc")[
  "total"])
 fv=float(cQ(ids,alphabet_mode="unesc")[
  "total"])
 hZ=float(cQ(ids,alphabet_mode="nonesc")["total"
  ])
 fg=float(cQ(ids,alphabet_mode="octesc")[
  "total"])
 et=float(cQ(ids,alphabet_mode="septesc")[
  "total"])
 ic=float(cQ(ids,alphabet_mode="senesc")["total"
  ])
 gl=float(h9(ids)["total"])
 dC=float(er(ids)["total"])
 gu=float(im(ids)["total"])
 fV=float(hy(ids)["total"])
 hm=float(i2(ids)["total"])
 nL=float(qd(ids)["total"]);jN=float(me(ids)["total"])
 j3=float(ms(ids)["total"])
 jR=float(mn(ids)["total"]);qi=float(sm(ids)["total"])
 nk=float(pR(ids)["total"]);lH=float(nJ(ids)["total"])
 mD=float(oR(ids)["total"]);mH=float(oT(ids)["total"])
 mk=float(os(ids)["total"]);on=float(qW(ids)["total"])
 q0=float(sR(ids)["total"]);hj=float(iZ(ids)["total"])
 oZ=float(rC(ids)["total"])
 hd=float(iU(ids)["total"])
 hf=float(iW(ids)["total"])
 he=float(iV(ids)["total"])
 hh=float(iY(ids)["total"])
 ha=float(iS(ids)["total"])
 hc=float(iT(ids)["total"])
 hg=float(iX(ids)["total"])
 mL=float(oY(ids)["total"]);oX=float(rA(ids)["total"])
 oU=float(rx(ids)["total"]);nN=float(qf(ids)["total"])
 nM=float(qe(ids)["total"]);nH=float(qb(ids)["total"])
 oV=float(ry(ids)["total"]);om=float(qV(ids)["total"])
 o4=float(rE(ids)["total"]);mZ=float(pC(ids)["total"])
 nT=float(qo(ids)["total"]);m0=float(pD(ids)["total"])
 m8=float(pJ(ids)["total"]);ow=float(q1(ids)["total"])
 pB=float(rM(ids)["total"]);k3=float(nj(ids)["total"])
 oN=float(rq(ids)["total"])
 ie=float(j1(ids)["total"])
 o2=float(rD(ids)["total"]);mM=float(o3(ids)["total"])
 lB=float(nI(ids)["total"]);rB=float(to(ids)["total"])
 i8=float(kQ(ids)["total"]);n8=float(qD(ids)["total"])
 e3=float(fR(ids,0.5)[0])if n else 0.0
 jJ=float(lW(ids)["total"])
 lX=float(n6(ids)["total"]);lU=float(n3(ids)["total"])
 n2=float(qz(ids)["total"]);lV=float(n4(ids)["total"])
 n5=float(qB(ids)["total"])
 ii=float(j6(ids)["total"])
 n1=float(qw(ids)["total"]);mN=float(o5(ids)["total"])
 ho=float(i7(ids)["total"])
 fW=float(hA(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];r5=k8(ids)
 pm_c=sM(ids);gol=jx(ids);rans_c=ov(ids);tans_c=oM(ids)
 nS,_,_=hL(freq)
 lI=float(sum(f*nS[x]for x,f in freq.items()))
 gq=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sn=n*h_bits;_,qy=sr(ids);bwt=pI(ids);ppm=qY(ids)
 ctw=pS(ids);rep=fk(ids);dmc=pY(ids)
 lY=float(n7(ids)["total"])
 h3=[("heptaicosary",b_lz),("hexaicosary",cS),(
  "pentaicosary",co),("icositetradary",
  bN),("icositridary",cn),(
  "icosididary",cT),("icosihenary",cU),(
  "icosary",ga),("enneadecary",cI),(
  "octodecary",dz),("heptadecary",cP),(
  "hexadecary",dt),("pentadecary",cX),(
  "tetradecary",c4),("tridecary",eu),(
  "duodecary",ef),("undecary",fv),("nonary",
  hZ),("octonary",fg),("septenary",et)
  ,("senary",ic),("quinary",gl),("quaternary",
  dC),("ternary",gu),("decimal",fV),(
  "binary",hm),("hex",nL),("octal",jN),("shell"
  ,j3),("regex",jR),("js",qi),("css",nk),(
  "hent",lH),("uesc",mD),("utf7",mH),("puny",
  mk),("pct",on),("qp",q0),("base91",hj),(
  "z85",oZ),("base45",hd),("base62",hf),(
  "base58",he),("base85",hh),("base16",ha),
  ("base32",hc),("base64",hg),("yenc",mL),(
  "xxe",oX),("uue",oU),("hqx",nN),("hog",nM),
  ("grp",nH),("wad",oV),("pak",om),("zoo",o4)
  ,("arc",mZ),("lha",nT),("arj",m0),("cab",m8
  ),("rar",ow),("ar",pB),("cpio",k3),("tar",
  oN),("7z",ie),("zip",o2),("zlib",mM),(
  "gzip",lB),("xz",rB),("bzip2",i8),("lzx",
  n8),("lznt1",jJ),("lzrw",lX),("lzjb",lU
  ),("lzf",n2),("lzma",lV),("lzo",n5),("snappy",
  ii),("lz4",n1),("zstd",mN),("brotli",
  ho),("deflate",fW),("lzss",lY),("lzw",
  float(qC(ids)["total"])),("lz77",lY),("adaptive_huffman",
  float(fS(ids))),("elias_delta",float(r5["totals"][
  "delta"])),("elias_gamma",float(r5["totals"]["gamma"])),(
  "elias_omega",float(r5["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",lI),
  ("shannon_length",gq),("fixed_length",float(n*m9(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",sn),(
  "arithmetic_terminated",sn+2 if n else 0.0),("adaptive_arithmetic"
  ,e3),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",qy)]
 jb=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  h3)
 elems=core["elements"];counts=core["counts"];nY=counts.get("literal",0)
 rep_n=0;li=0;tb=nY;hT=core["archive_blocks"]
 ft=core["extra_n"];rR=core["chunks"]
 def oJ(vals):
  return(r12(sB(vals)),r12(od(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sN(vals)))
 def no(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kY(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qr=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 sp=sorted(qr,key=lambda r:(-r[1],repr(r[0])))[:10]
 lQ=sorted(qr,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=m9(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mv=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "a_chars",split["a_chars"]),("heptaicosary_digit_chars",split[
  "heptaicosary_digit_chars"]),("backslash_chars",split["backslash_chars"
  ]),("hexaicosary_digit_chars",split["hexaicosary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 s4=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];i9=[e[6]for e in elems]
 gk=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sn),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tb,nY,rep_n,li,rR,
  hT,ft,n,r12(ratio(tb,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+li,tb)),oJ(ml_vals),oJ(of_vals)
  ,oJ(i9),no(ml_vals),no(of_vals),no
  (core["rep_slots"]),no([e[2]for e in elems]),mv,(core[
  "wlit"],core["chunk_size"],core["window"]),(rR,hT,
  ft),(tb,rR,n),tuple(sp),tuple(lQ),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  s4,kY((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kY((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rR,rR),("header_block",hT,rR),(
  "extra_block",ft,rR),("token",tb,tb),(
  "literal",nY,tb),("rep_match",rep_n,tb),(
  "explicit_match",li,tb),("match",rep_n+li,tb)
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
 j9=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jP,prev=[],None
 for k in ks:
  pc=cQ(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   r0=(0.0,)*6
  else:
   r0=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jP.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+r0);prev=vals
 cm=(gk,jb,j9,tuple(
  jP))
 primary=per_token
 def ka(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cQ(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kR(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 ip=[ka("line_76",line_size=76),ka("line_72",
  line_size=72),ka("no_wrapping",line_size=0),ka(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),ka
  ("minimal_heptaicosary",alphabet_mode="minimal"),ka(
  "hexaicosary_escape",alphabet_mode="hexaicosesc"),ka(
  "pentaicosary_escape",alphabet_mode="pentaicosesc"),ka(
  "icositetradary_escape",alphabet_mode="icositetresc"),ka(
  "icositridary_escape",alphabet_mode="icositriesc"),ka(
  "icosididary_escape",alphabet_mode="icosididesc"),ka(
  "icosihenary_escape",alphabet_mode="icosihenesc"),ka(
  "icosary_escape",alphabet_mode="icosaesc"),ka(
  "enneadecary_escape",alphabet_mode="enneaesc"),ka(
  "octodecary_escape",alphabet_mode="octaesc"),ka(
  "heptadecary_escape",alphabet_mode="heptaesc"),ka(
  "hexadecary_escape",alphabet_mode="hexaesc"),ka(
  "pentadecary_escape",alphabet_mode="pentaesc"),ka(
  "tetradecary_escape",alphabet_mode="tetraesc"),ka(
  "tridecary_escape",alphabet_mode="triesc"),ka(
  "duodecary_escape",alphabet_mode="duoesc"),ka(
  "undecary_escape",alphabet_mode="unesc"),ka("nonary_escape",
  alphabet_mode="nonesc"),ka("octonary_escape",alphabet_mode=
  "octesc"),ka("septenary_escape",alphabet_mode="septesc"),
  ka("senary_escape",alphabet_mode="senesc"),ka(
  "quinary_escape",alphabet_mode="quinesc"),ka(
  "quaternary_escape",alphabet_mode="quatesc"),ka(
  "ternary_escape",alphabet_mode="ternesc"),ka("decimal_escape",
  alphabet_mode="descesc"),ka("decimal_entity",alphabet_mode=
  "dent"),ka("binary_escape",alphabet_mode="binesc"),ka
  ("hex_escape",alphabet_mode="hexesc"),ka("octal_escape",
  alphabet_mode="octalesc"),ka("shell_escape",alphabet_mode=
  "shellesc"),ka("regex_escape",alphabet_mode="regexesc"),
  ka("js_escape",alphabet_mode="jsesc"),ka("css_escape"
  ,alphabet_mode="cssesc"),ka("html_entity",alphabet_mode="hent"
  ),ka("chr_printable",alphabet_mode="chrprint"),ka(
  "checksum_double_sha256",alphabet_mode="check"),ka("lf",
  line_mode="lf"),ka("longer_label",label_mode="longer"),
  ka("no_header_footer",container_mode="no_header_footer"),
  ka("header_footer_excluded",container_mode=
  "header_footer_excluded"),ka("crlfs_excluded",container_mode=
  "crlfs_excluded"),ka("container_excluded",container_mode=
  "data_only"),ka("data_8bit",data_mode="byte8"),ka(
  "data_utf8_newline",data_mode="utf8"),ka("data_dictionary",
  data_mode="dictionary"),ka("reversed",list(reversed(ids))),
  ka("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),ka("hapax_removed",[x for x in ids if x not in hapax]),
  ka("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  ip.append(ka(f"cap_{cap_k}_overflow",kR(
   cap_k)))
 half=n//2
 sI=[ka("first_half",ids[:half]),ka("second_half",
  ids[half:]),ka("even_positions",ids[1::2]),ka(
  "odd_positions",ids[0::2])]
 if hapax:
  nr=gW(hapax)[0];pZ=[x for x in ids if x!=nr]
 else:
  pZ=list(ids)
 r3=[]
 for x in ids:
  r3.append(x)
  if x in hapax:
   r3.append(x)
 jZ=[ka("drop_one_hapax_type",pZ),ka(
  "duplicate_hapax",r3)]
 variants=(tuple(ip),tuple(sI),tuple(jZ))
 sgt=s6(freq)if n else{"h":0.0,"p0":0.0}
 rj=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mp(freq)[0];katz_h=hN(freq)[0];jm_h=lc(jm_qs(freqs))
 kn_h,mkn_h,_=lN(freq);wb_h,oW,_=mJ(freq)
 r9,q9,sd_b=ea(ids);huff_l=ratio(lI,n)
 oE=ratio(gq,n);sd=float(m9(v))if v>1 else 0.0
 iN=(fR(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qy,n)
 lz_c=len(lT(ids)["phrases"]);su=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sO=ratio(sum(ppm["escape_counts"].values()),n)
 r9=[("heptaicosary",ratio(b_lz,n)*ln2),("hexaicosary",ratio(
  cS,n)*ln2),("pentaicosary",ratio(co,n)*
  ln2),("icositetradary",ratio(bN,n)*ln2),(
  "icositridary",ratio(cn,n)*ln2),("icosididary",ratio(
  cT,n)*ln2),("icosihenary",ratio(cU,n)*ln2
  ),("icosary",ratio(ga,n)*ln2),("enneadecary",ratio(
  cI,n)*ln2),("octodecary",ratio(dz,n)*ln2),
  ("heptadecary",ratio(cP,n)*ln2),("hexadecary",ratio(
  dt,n)*ln2),("pentadecary",ratio(cX,n)*ln2)
  ,("tetradecary",ratio(c4,n)*ln2),("tridecary",ratio(
  eu,n)*ln2),("duodecary",ratio(ef,n)*ln2),(
  "undecary",ratio(fv,n)*ln2),("nonary",ratio(hZ,n)
  *ln2),("octonary",ratio(fg,n)*ln2),("septenary",ratio(
  et,n)*ln2),("senary",ratio(ic,n)*ln2),("quinary"
  ,ratio(gl,n)*ln2),("quaternary",ratio(dC,n)*
  ln2),("ternary",ratio(gu,n)*ln2),("decimal",ratio(
  fV,n)*ln2),("binary",ratio(hm,n)*ln2),("hex",ratio
  (nL,n)*ln2),("octal",ratio(jN,n)*ln2),("shell",ratio(
  j3,n)*ln2),("regex",ratio(jR,n)*ln2),("js",ratio(
  qi,n)*ln2),("css",ratio(nk,n)*ln2),("hent",ratio(
  lH,n)*ln2),("uesc",ratio(mD,n)*ln2),("utf7",ratio(
  mH,n)*ln2),("puny",ratio(mk,n)*ln2),("pct",ratio(
  on,n)*ln2),("qp",ratio(q0,n)*ln2),("base91",ratio(
  hj,n)*ln2),("z85",ratio(oZ,n)*ln2),("base45",ratio(
  hd,n)*ln2),("base62",ratio(hf,n)*ln2),("base58",
  ratio(he,n)*ln2),("base85",ratio(hh,n)*ln2),(
  "base16",ratio(ha,n)*ln2),("base32",ratio(hc,n)*ln2
  ),("base64",ratio(hg,n)*ln2),("yenc",ratio(mL,n)*ln2)
  ,("xxe",ratio(oX,n)*ln2),("uue",ratio(oU,n)*ln2),("hqx",
  ratio(nN,n)*ln2),("hog",ratio(nM,n)*ln2),("grp",ratio(
  nH,n)*ln2),("wad",ratio(oV,n)*ln2),("pak",ratio(om
  ,n)*ln2),("zoo",ratio(o4,n)*ln2),("arc",ratio(mZ,n)*ln2),
  ("lha",ratio(nT,n)*ln2),("arj",ratio(m0,n)*ln2),("cab",
  ratio(m8,n)*ln2),("rar",ratio(ow,n)*ln2),("ar",ratio(
  pB,n)*ln2),("cpio",ratio(k3,n)*ln2),("tar",ratio(
  oN,n)*ln2),("7z",ratio(ie,n)*ln2),("zip",ratio(
  o2,n)*ln2),("zlib",ratio(mM,n)*ln2),("gzip",ratio(
  lB,n)*ln2),("xz",ratio(rB,n)*ln2),("bzip2",ratio(
  i8,n)*ln2),("lzx",ratio(n8,n)*ln2),("lznt1",ratio(
  jJ,n)*ln2),("lzrw",ratio(lX,n)*ln2),("lzjb",ratio(
  lU,n)*ln2),("lzf",ratio(n2,n)*ln2),("lzma",ratio(
  lV,n)*ln2),("lzo",ratio(n5,n)*ln2),("snappy",ratio(
  ii,n)*ln2),("lz4",ratio(n1,n)*ln2),("zstd",ratio(
  mN,n)*ln2),("brotli",ratio(ho,n)*ln2),("deflate",
  ratio(fW,n)*ln2),("lzss",ratio(lY,n)*ln2),("lzw",
  ratio(qC(ids)["total"],n)*ln2),("lz77",ratio(lY,n)*ln2),(
  "adaptive_huffman",ratio(fS(ids),n)*ln2),("elias_delta",
  ratio(r5["totals"]["delta"],n)*ln2),("elias_gamma",ratio(r5[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(r5["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sO),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",su),(
  "huffman",huff_l*ln2),("shannon_length",oE*ln2),("fixed_length",
  sd*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sn+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  iN*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rj),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  oW),("perks",hB(freqs,ratio(1,v))[0]),("laplace",
  hB(freqs,1.0)[0]),("jeffreys",hB(freqs,0.5)[0]),(
  "wolpert_wolf",hB(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sG(freqs)["primary"])]+r9
 mm={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 s5=sd_b/ln2;entropy_comp=[]
 for label,val in r9:
  val_b=val if label in mm else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,s5)),r12(ratio(val_b-per_token,s5))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in q9]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pT=nl=rX=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pT+=ratio(count,v)
  nl+=ratio(k*count,n)
  nF=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rX+=nF
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qx=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qx
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pT),r12(nl),r12(nF),r12(rX),r12(qx),r12
   (cum_lz),r12(sB([occ_lengths[i]for i in idx])),r12(sB([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rX+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sB([occ_lengths[i
  ]for i in gt_idx])),r12(sB([first_pos[x]for x in gt]))))
 ni=(h_bits,per_token)
 hC=gW(x for x,f in freq.items()if f>=3);per_id=[]
 sT,sS={},{}
 for ident in hC:
  f=freq[ident];p=ratio(f,n);oC= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sJ=list(ids);sJ.remove(ident)
  rv=[x for x in ids if x!=ident]
  def leave(seq):
   rh=jv(seq)
   hb=(dB(rh)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cQ(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,ni):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qP=leave(sJ);typ,ru=leave(rv)
  sT[ident]=ru[1]-ni[1];sS[ident]=qP[1]-ni[1]
  kL=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(oC),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kL),r12(ratio(kL,b_lz)))+occ+typ)
 if hC:
  m4=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rN=[gW(x for x in hC if test(sT[x]))for
   test in m4]
  nu=sorted(hC,key=lambda x:(-freq[x],repr(x)))
  p1=sorted(hC,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sT[x]),r12(sS[x])
    )
  eligible=(len(hC),stats4([sT[x]for x in hC]),
   stats4([sS[x]for x in hC]),[(len(bd),bd)for bd in
   rN],[entry(x)for x in nu[:10]],[entry(x)for x in p1[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(od(vals)),r12(sN(vals))]
  bands={"above_mean":gW(x for x,f in freq.items()if f*v>n),
   "at_mean":gW(x for x,f in freq.items()if f*v==n),
   "below_mean":gW(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"heptaicosary":cm,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mC(ids):
 freq=jv(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def np():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jf():
 out=[]
 for text in np():
  out+=re.findall(r"analyze_results identifier-heptaicosary-escape",text,
   flags=re.IGNORECASE)
 return out
def ee():
 return sum(len(re.findall(r"identifier-heptaicosary-escape",t,flags=re.
  IGNORECASE))for t in np())
def test_analyze_results_identifier_heptaicosary_escape_total():
 ids=cW();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_heptaicosary_escape_maximum():
 ids=cW()
 assert max(jv(ids).values())==EXPECTED_MAX_FREQUENCY
 assert g9(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_heptaicosary_escape_minimum():
 ids=cW()
 assert min(jv(ids).values())==EXPECTED_MIN_FREQUENCY
 assert g9(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_heptaicosary_escape_plugin():
 sQ=bM(cW())
 assert sQ["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_heptaicosary_escape_primary():
 sQ=bM(cW())
 assert sQ["heptaicosary"]==EXPECTED_HEPTAICOSARY
 assert sQ["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HEPTAICOSARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","a_chars",
  "heptaicosary_digit_chars","backslash_chars","hexaicosary_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==27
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HEPTAICOSARY[1])==106
 assert EXPECTED_HEPTAICOSARY[1][0][0]=="heptaicosary"
 assert EXPECTED_HEPTAICOSARY[1][1][0]=="hexaicosary"
 assert EXPECTED_HEPTAICOSARY[1][2][0]=="pentaicosary"
 assert EXPECTED_HEPTAICOSARY[1][3][0]=="icositetradary"
 assert EXPECTED_HEPTAICOSARY[1][4][0]=="icositridary"
 assert EXPECTED_HEPTAICOSARY[1][5][0]=="icosididary"
 assert EXPECTED_HEPTAICOSARY[1][6][0]=="icosihenary"
 assert EXPECTED_HEPTAICOSARY[1][7][0]=="icosary"
 assert EXPECTED_HEPTAICOSARY[1][8][0]=="enneadecary"
 assert EXPECTED_HEPTAICOSARY[1][9][0]=="octodecary"
 assert EXPECTED_HEPTAICOSARY[1][10][0]=="heptadecary"
 assert EXPECTED_HEPTAICOSARY[1][11][0]=="hexadecary"
 assert EXPECTED_HEPTAICOSARY[1][12][0]=="pentadecary"
 assert EXPECTED_HEPTAICOSARY[1][13][0]=="tetradecary"
 assert EXPECTED_HEPTAICOSARY[1][14][0]=="tridecary"
 assert EXPECTED_HEPTAICOSARY[1][15][0]=="duodecary"
 assert EXPECTED_HEPTAICOSARY[1][16][0]=="undecary"
 assert EXPECTED_HEPTAICOSARY[1][17][0]=="nonary"
 assert EXPECTED_HEPTAICOSARY[1][18][0]=="octonary"
 assert EXPECTED_HEPTAICOSARY[1][19][0]=="septenary"
 assert EXPECTED_HEPTAICOSARY[1][20][0]=="senary"
 assert EXPECTED_HEPTAICOSARY[1][21][0]=="quinary"
 assert EXPECTED_HEPTAICOSARY[1][22][0]=="quaternary"
 assert EXPECTED_HEPTAICOSARY[1][23][0]=="ternary"
 assert EXPECTED_HEPTAICOSARY[1][24][0]=="decimal"
 assert EXPECTED_HEPTAICOSARY[1][25][0]=="binary"
 assert EXPECTED_HEPTAICOSARY[1][26][0]=="hex"
 assert EXPECTED_HEPTAICOSARY[1][27][0]=="octal"
 assert EXPECTED_HEPTAICOSARY[1][28][0]=="shell"
 assert EXPECTED_HEPTAICOSARY[1][29][0]=="regex"
 assert EXPECTED_HEPTAICOSARY[1][30][0]=="js"
 assert EXPECTED_HEPTAICOSARY[1][31][0]=="css"
 assert EXPECTED_HEPTAICOSARY[1][32][0]=="hent"
 assert EXPECTED_HEPTAICOSARY[1][33][0]=="uesc"
 assert EXPECTED_HEPTAICOSARY[1][34][0]=="utf7"
 assert EXPECTED_HEPTAICOSARY[1][35][0]=="puny"
 assert EXPECTED_HEPTAICOSARY[1][36][0]=="pct"
 assert EXPECTED_HEPTAICOSARY[1][37][0]=="qp"
 assert EXPECTED_HEPTAICOSARY[1][38][0]=="base91"
 assert EXPECTED_HEPTAICOSARY[1][39][0]=="z85"
 assert EXPECTED_HEPTAICOSARY[1][40][0]=="base45"
 assert EXPECTED_HEPTAICOSARY[1][41][0]=="base62"
 assert EXPECTED_HEPTAICOSARY[1][42][0]=="base58"
 assert EXPECTED_HEPTAICOSARY[1][43][0]=="base85"
 assert EXPECTED_HEPTAICOSARY[1][44][0]=="base16"
 assert EXPECTED_HEPTAICOSARY[1][45][0]=="base32"
 assert EXPECTED_HEPTAICOSARY[1][46][0]=="base64"
 assert EXPECTED_HEPTAICOSARY[1][47][0]=="yenc"
 assert EXPECTED_HEPTAICOSARY[1][48][0]=="xxe"
 assert EXPECTED_HEPTAICOSARY[1][49][0]=="uue"
 assert EXPECTED_HEPTAICOSARY[1][50][0]=="hqx"
 assert EXPECTED_HEPTAICOSARY[1][51][0]=="hog"
 assert EXPECTED_HEPTAICOSARY[1][52][0]=="grp"
 assert EXPECTED_HEPTAICOSARY[1][53][0]=="wad"
 assert EXPECTED_HEPTAICOSARY[1][54][0]=="pak"
 assert EXPECTED_HEPTAICOSARY[1][55][0]=="zoo"
 assert EXPECTED_HEPTAICOSARY[1][56][0]=="arc"
 assert EXPECTED_HEPTAICOSARY[1][57][0]=="lha"
 assert EXPECTED_HEPTAICOSARY[1][58][0]=="arj"
 assert EXPECTED_HEPTAICOSARY[1][59][0]=="cab"
 assert EXPECTED_HEPTAICOSARY[1][60][0]=="rar"
 assert EXPECTED_HEPTAICOSARY[1][61][0]=="ar"
 assert EXPECTED_HEPTAICOSARY[1][62][0]=="cpio"
 assert EXPECTED_HEPTAICOSARY[1][63][0]=="tar"
 assert EXPECTED_HEPTAICOSARY[1][64][0]=="7z"
 assert EXPECTED_HEPTAICOSARY[1][65][0]=="zip"
 assert EXPECTED_HEPTAICOSARY[1][66][0]=="zlib"
 assert EXPECTED_HEPTAICOSARY[1][67][0]=="gzip";assert prim[42][22][7][0]=="a_count"
 assert prim[42][22][8][0]=="heptaicosary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="hexaicosary_digit_count"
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
 assert EXPECTED_HEPTAICOSARY[1][68][0]=="xz"
 for row in EXPECTED_HEPTAICOSARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HEPTAICOSARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_heptaicosary_escape_prefix():
 rows=EXPECTED_HEPTAICOSARY[3];prim=EXPECTED_HEPTAICOSARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_heptaicosary_escape_variants():
 sQ=bM(cW())
 assert sQ["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==56
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_heptaicosary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_heptaicosary_escape_comp():
 sQ=bM(cW())
 assert sQ["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==139
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["heptaicosary",
  "hexaicosary","pentaicosary","icositetradary","icositridary",
  "icosididary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sQ["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sQ["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_heptaicosary_escape_spectrum():
 sQ=bM(cW())
 assert sQ["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_heptaicosary_escape_eligible():
 sQ=bM(cW())
 assert sQ["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_heptaicosary_escape_elig_ids():
 pF=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pF+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pF)==EXPECTED_ELIGIBLE[0]
 assert len(set(pF))==len(pF);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pF);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_heptaicosary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pH=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pH==sorted(pH)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_heptaicosary_escape_summary():
 sQ=bM(cW())
 assert sQ["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_heptaicosary_escape_bands():
 sQ=bM(cW())
 assert sQ["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_heptaicosary_escape_top_shares():
 ids=cW();assert mC(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_heptaicosary_escape_top10():
 freq=jv(cW())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_heptaicosary_escape_bottom10():
 freq=jv(cW())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_heptaicosary_escape_dist():
 freq=jv(cW())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_heptaicosary_escape_probes():
 gamma=0.5772156649015328606;assert abs(r1(1)+gamma)<1e-9
 assert abs(rt(1)-math.pi**2/6)<1e-9;assert fd(5)=="00101"
 assert e9(5)=="01101";assert fh(4)=="101000"
 assert b6(1)==[0];assert b6(2)==[1]
 assert b6(3)==[0,0];assert b6(4)==[1,0]
 assert d7(0)==8
 assert bG(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0
  ,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0),0,0),[])
 assert bG(b"\x00","primary",64,b"\r\n")[0]==b"\\a00"
 assert bG(b"Hello","primary",64,b"\r\n")[0]==b"\\a2I\\a3K\\a40"b"\\a40\\a43"
 assert bG(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\a00\\a9C"
 assert bG(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\a0\\a1\\aA\\a9C"
 assert bG(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]==b"\\z00\\z9L"
 assert a5(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a5(b"\\z9M\r\n","hexaicosesc",64,b"\r\n",[
  4])is None
 assert bG(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]==b"\\y00\\yA5"
 assert a5(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a5(b"\\yA6\r\n","pentaicosesc",64,b"\r\n",
  [4])is None
 assert bG(b"\x00\xff","icositetresc",64,b"\r\n")[0]==b"\\k00\\kAF"
 assert a5(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a5(b"\\kB0\r\n","icositetresc",64,b"\r\n",
  [4])is None
 assert bG(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert a5(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a5(b"\\gB3\r\n","icositriesc",64,b"\r\n",[
  4])is None
 assert bG(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert a5(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a5(b"\\vBE\r\n","icosididesc",64,b"\r\n",[
  4])is None
 assert bG(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert a5(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a5(b"\\wC4\r\n","icosihenesc",64,b"\r\n",[
  4])is None
 assert bG(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert a5(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a5(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert bG(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert a5(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a5(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert bG(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert a5(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a5(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bG(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert a5(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a5(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert bG(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert a5(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a5(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bG(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert a5(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a5(b"\\p121\r\n","pentaesc",64,b"\r\n",[5]
  )is None
 assert bG(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert a5(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a5(b"\\q144\r\n","tetraesc",64,b"\r\n",[5]
  )is None
 assert bG(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert a5(b"\\t000\\t168\r\n","triesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a5(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bG(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bG(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bG(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bG(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bG(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bG(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bG(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\a3B\\a00"
 assert a5(b"\\a00\r\n","primary",64,b"\r\n",[4])\
  ==b"\x00"
 assert a5(b"\\a2I\\a3K\r\n","primary",64,b"\r\n",
  [8])==b"He"
 assert a5(b"\\a9C\r\n","primary",64,b"\r\n",[4])\
  ==b"\xff"
 assert a5(b"\\a0a\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0b\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0c\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0d\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0e\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0f\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0g\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0h\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0i\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0j\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0k\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0l\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0m\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0n\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0o\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0p\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0q\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a9D\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\aQQ\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\a0R\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert a5(b"a00\r\n","primary",64,b"\r\n",[3])is None
 assert a5(b"\\a0\r\n","primary",64,b"\r\n",[3])is None
 assert a5(b"\\a0\\a1\\aA\\a9C\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert a5(b"\\a00\r\n","minimal",64,b"\r\n",[4])is None
 assert a5(b"\\d000\\d193\r\n","duoesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a5(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert a5(b"\\u000\\u212\r\n","unesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a5(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert a5(b"\\9000\\9313\r\n","nonesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a5(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert a5(b"\\8000\\8377\r\n","octesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a5(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert a5(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a5(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert a5(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert a5(b"\\t100111\r\n","ternesc",64,b"\r\n",[
  8])is None
 assert bG(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert a5(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bG(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert a5(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert a5(b"Hi&<>$'\\a3B\\a00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert a5(b"\\a00 \r\n","primary",64,b"\r\n",[5])is None
 assert a5(b"\\a00\t\r\n","primary",64,b"\r\n",[5]
  )is None
 assert a5(b"\xff\\n00\r\n","primary",64,b"\r\n",[
  5])is None
 na=bG(b"foob","check",64,b"\r\n")
 q2=a5(na[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in na[3]])
 assert q2[:4]==b"foob";assert len(q2)==8
 single=cQ(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["heptaicosary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["heptaicosary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("a_count",single["data_bytes"])
 assert single["fields"][8]==("heptaicosary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("hexaicosary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cQ(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cQ(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qu=cQ([f"x{i}"for i in range(70)]);assert qu["chunks"]==1
 assert qu["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"hexaicosesc"},{"alphabet_mode":"pentaicosesc"},{
  "alphabet_mode":"icositetresc"},{"alphabet_mode":"icositriesc"},{
  "alphabet_mode":"icosididesc"},{"alphabet_mode":"icosihenesc"},{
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
  assert cQ(seq,**kw)["decode_ok"]is True,kw
 assert h9(seq)["decode_ok"]is True
 assert er(seq)["decode_ok"]is True
 assert im(seq)["decode_ok"]is True
 assert ms(seq)["decode_ok"]is True
 assert mn(seq)["decode_ok"]is True;assert sm(seq)["decode_ok"]is True
 assert pR(seq)["decode_ok"]is True;assert nJ(seq)["decode_ok"]is True
 assert os(seq)["decode_ok"]is True;assert qW(seq)["decode_ok"]is True
 assert iZ(seq)["decode_ok"]is True;assert rC(seq)["decode_ok"]is True
 assert iU(seq)["decode_ok"]is True
 assert iU(seq)["decode_ok"]is True
 assert iW(seq)["decode_ok"]is True;assert ry(seq)["decode_ok"]is True
 assert qV(seq)["decode_ok"]is True;assert pC(seq)["decode_ok"]is True
 assert pD(seq)["decode_ok"]is True;assert pJ(seq)["decode_ok"]is True
 assert q1(seq)["decode_ok"]is True;assert rM(seq)["decode_ok"]is True
 assert nj(seq)["decode_ok"]is True
 assert j1(seq)["decode_ok"]is True;assert rD(seq)["decode_ok"]is True
 assert o3(seq)["decode_ok"]is True;assert nI(seq)["decode_ok"]is True
 assert to(seq)["decode_ok"]is True;assert kQ(seq)["decode_ok"]is True
 assert qD(seq)["decode_ok"]is True;assert lW(seq)["decode_ok"]is True
 assert n3(seq)["decode_ok"]is True;assert qz(seq)["decode_ok"]is True
 assert n4(seq)["decode_ok"]is True;assert qB(seq)["decode_ok"]is True
 assert j6(seq)["decode_ok"]is True;assert qw(seq)["decode_ok"]is True
 assert o5(seq)["decode_ok"]is True
 assert i7(seq)["decode_ok"]is True
 assert hA(seq)["decode_ok"]is True
 assert n7(seq)["decode_ok"]is True;assert rL(seq)["decode_ok"]is True
 assert fS(seq)==rL(seq)["total"];empty=bM([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["heptaicosary"][3]==()
 q5=bM(["a"]*20);assert q5["eligible"][0]==1
 assert q5["plugin"][0]==0.0;assert q5["primary"]>0.0
 oe=["a","b","a","c","a","b"];mixed=bM(oe)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sM(seq)["decode_ok"]is True
 assert jx(seq)["decode_ok"]is True
 assert oM(seq)["decode_ok"]is True;assert ov(seq)["decode_ok"]is True
 assert k8(seq)["decode_ok"]is True;assert qC(seq)["decode_ok"]is True
def test_analyze_results_identifier_heptaicosary_escape_first_last():
 ids=cW();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jf()==EXPECTED_DOC_ANCHORS
 assert ee()==EXPECTED_DOC_OCCURRENCES
