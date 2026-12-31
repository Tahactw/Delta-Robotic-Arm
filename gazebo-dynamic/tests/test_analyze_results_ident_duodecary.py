"""Static parity contract (#8888): scripts/analyze_results.py identifier-duodecary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_duodecary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_duodecary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_DUODECARY,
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
def b8():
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
def iw(ids):
 return Counter(ids)
def gb(ids,target):
 return sorted(x for x,f in iw(ids).items()if f==target)
def ne(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def rz(vals):
 return sum(vals)/len(vals)if vals else 0.0
def rL(vals):
 if not vals:
  return 0.0
 mu=rz(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(rz(vals)),r12(ne(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def cD(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def q0(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def qr(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def rE(freqs,n=None,v=None,js=None,mX=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if mX is None:
  mX=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,mX):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=q0(big_a+1)-sum(((f+a)/big_a)*q0(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);rv=rows[0]if rows else None
 for r in rows:
  if rv is None or r["w"]>rv["w"]:
   rv=r
 return{"rows":rows,"primary":primary,"map":rv,"n":n,"v":v}
hn=0.5772156649015328606
def cA(k):
 o9=sum(1/j for j in range(1,k));psi_k= -hn+o9
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 pf=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*pf
def cB(freq):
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
def dd(ids):
 freq=iw(ids);n,v=len(ids),len(freq)
 j8=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 iV=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in j8],[(label,0.0)for label in
   iV],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=cD(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 rI=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+cA(f))for f in freq.
  values())
 oN=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=oN*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  pu=0.0
  for ident,f in freq.items():
   rT=dict(freq);rT[ident]-=1;pu+=(f/n)*cD(rT)
  mO=n*h-(n-1)*pu
 else:
  mO=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 q8=[("miller_madow",h+corr),("panzeri_treves",rI),(
  "grassberger",grassberger),("hausser_strimmer",cB(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",mO)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 r0=sum(1 for f in freq.values()if f>10)
 qX=sum(1 for f in freq.values()if 2<=f<=10)
 jQ=(r0+qX/theta if theta>0 else float(v))
 if oN>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/oN*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/oN+v1/oN*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 iz=(v/oN if oN>0 else float(v))
 qa=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",jQ),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  iz),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return q8,qa,sd_b
def gB(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=q0(big_a+1)-sum(((f+beta)/big_a)*q0(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def fC(freqs,rU):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or rU>=1:
  return 0.0
 return-sum((1-rU)*(f/n)*math.log((1-rU)*(f/n))for f in freqs)
def sl(freqs,rU,split):
 base=fC(freqs,rU)
 if rU>0 and split>0:
  return base+rU*math.log(split/rU)
 return base
def lE(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);rU=v1/(n+v1)if n+v1>0 else 0.0
 return(fC(freqs,rU),sl(freqs,rU,v1),rU)
def j9(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def ic(ps,qs):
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
def kn_qs(freqs,oU=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=oU*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-oU,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fi(freq):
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
 _,_,_,_,c1,c2,c3=fi(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def kH(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return j9(qs),j9(qms),lam
def gN(freq):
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
def kG(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(j9(jm_qs(freqs)),gN(freq))
def pj(freq,nN=5,oU=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>nN for f in freqs];qY=n if n_q is None else n_q
 qs=[(f-oU)/qY if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);rU=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  r6=sum(u for u,s in zip(lower,seen)if not s)
  alpha=rU/r6 if r6 else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":j9(qs),"alpha":alpha,"r":rU,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def gM(freq):
 raw=pj(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,nN=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>nN for f in freqs];qY=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/qY if s and qY else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":j9(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def li(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def es(freq,kmax=10,qy=False,use_z=True,i6=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 pN=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(pN):
  q=pN[idx-1]if idx else 0;t=(pN[idx+1]if idx+1<len(pN)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in pN if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if i6 is not None:
  b=i6;a=rz([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if qy else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=rz(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def nC(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def r4(freq,kmax=10,qy=False,use_z=True,i6=None,
 rU=None,oU="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=es(freq,kmax=kmax,qy=
  qy,use_z=use_z,i6=i6)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if rU is None else rU
 def o6(k):
  if oU=="none":
   return float(k)
  if oU=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return nC(k,b)
 fstars=[o6(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":j9(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def i3(freq):
 raw=r4(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def cC(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def gL(sm):
 items=sorted(sm.items())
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
def bn(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hc(freq):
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
def do(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=gL(freq);h_bits=cD(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def eT(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def l4(x):
 return math.ceil(math.log2(x))if x>1 else 0
def kN(seq):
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
def rq(seq,lD=None):
 parse=kN(seq);v=(len(set(seq))if lD is None else lD)
 literal=l4(max(v,1))
 bits=sum(l4(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=l4(max(parse["dict_size"],1))
 return parse,float(bits)
def rr(seq):
 n=len(seq);freq=iw(seq)
 h_bits=(cD(freq)/math.log(2)if n else 0.0);parse,bits=rq(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def lt(x):
 return(1,x)if isinstance(x,str)else(0,x)
def i1(seq):
 sent="__sentinel__";rN=set(seq)
 while sent in rN:
  sent+="_"
 return sent
def hh(ranks):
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
def bE(ranks):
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
def k3(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def rZ(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bo(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def oG(seq,fr="first",pH=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=lt)
 if fr=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=bE([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=i1(seq);ext=seq+[sent]
  if fr=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hh([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=rZ(last)
 if pH is not None:
  gX=list(pH)
 elif sent is not None:
  gX=[sent]+alphabet
 else:
  gX=alphabet
 mtf=k3(last,gX)
 h_mtf_bits=bo(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bo(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 ma=[];idx=primary_index
 for _ in range(m):
  ma.append(last[idx]);idx=lf[idx]
 rS=ma[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  rS==ext,}
def pX(seq,nd=2,method="C",lA=True,pF=None):
 seq=list(seq);n=len(seq);sh=len(set(seq))
 si=(sh if pF is None else pF)
 contexts={o:{}for o in range(nd+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;iP=None
  for order in range(nd,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();qU=contexts[order].get(ctx)
   if not qU:
    escape_counts[order]+=1
    continue
   total=sum(qU.values());distinct=len(qU);c=qU.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;iP=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if iP is None:
   iP= -1;prob*=(1/si if si>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(iP)
  if lA or iP<0:
   top=nd
  else:
   top=iP
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   qU=contexts[order].setdefault(ctx,Counter());qU[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def mY(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def oQ(seq,nc=2,alpha=0.5,prior=0.5,jK=None):
 seq=list(seq);n=len(seq);sh=len(set(seq))
 sg=(sh if jK is None else jK);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def rD(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nc,t)+1)]
  for ctx in path:
   rD(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*sg)if sg>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  iW=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if sg>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*sg))
  l7=None;l6=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nc:
    new_pw=node["log_pe"]
   else:
    if l7 is not None:
     node["sum_child"]+=(l6-l7)
    new_pw=mY(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;l7,l6=old_pw,new_pw
  delta=nodes[()]["log_pw"]-iW;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def pK(node,depth,nc=2,prior=0.5):
 if depth==nc:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def iT(seq,tie="min_repr",j0="overlap",nN=2,cap=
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
  if j0=="nonoverlap":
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
  if best<nN:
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
def e1(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return e1(a,rules)+e1(b,rules)
def ep(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=iT(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*l4(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def oW(seq,alpha0=0.5,nN=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def nh(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[nh(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  bF=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=nN and(not guard or bF>st["tc"][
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
def nr(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def fY(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def og(freq,m,alloc="primary"):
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
def nt(seq,m=None,alloc="primary",d7="asc",rc=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=iw(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if d7=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=fY(freq)
 q=og(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nj=(list(range(n))if rc else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nj:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;q2=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*q2+math.log2(x_final)
 else:
  total_bits=float(8*(q2+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qj=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qj[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qj[slot]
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
 o2=list(reversed(seq))if rc else list(seq)
 decode_ok=bool(ok and decoded==o2)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":q2,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":q2-len
  (stack),"decoded":decoded}
def fZ(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def nL(seq,table_l=None,alloc="primary",d7="asc",
 rc=False,end_state=None,hf=None,spread=2654435761):
 seq=list(seq);freq=iw(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if d7=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=fY(freq)
 q=og(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=fZ(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nj=(list(range(n))if rc else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nj:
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
 initial=cur;q2=sum(nb_by_pos)
 if hf is None:
  hf=r_bits
 total_bits=float(hf+q2)if n else 0.0;stack=list(emitted)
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
 o2=list(reversed(seq))if rc else list(seq)
 decode_ok=bool(ok and decoded==o2 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":q2,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":q2 if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fa(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def e9(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fa(m)
 return q+1+(b-1 if rem<cutoff else b)
def dn(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fa(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def fo(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return fY(freq)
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
def iy(ids,ns="freq_desc",rb=None,unary="zeros_one"):
 ids=list(ids);freq=iw(ids);order=fo(ids,freq,ns)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rb is not None:
  m_star=rb
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(e9(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[e9(r,m_star)for r in occ_ranks]
 codewords={x:dn(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fa(m_star);ok=True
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
def dk(v):
 return 2*(v.bit_length()-1)+1
def dj(v):
 fl=v.bit_length()-1
 return dk(fl+1)+fl
def dl(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def e5(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def eh(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def ec(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return eh(fl+1)+suffix
def em(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def bG(v):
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
def eu(v):
 return"0"*(v-1)+"1"
hm=(("delta",ec,dj),("gamma",
 eh,dk),("omega",em,dl)
 ,("fibonacci",bG,e5),("unary",eu,
 lambda v:v))
def eF(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def eE(bits,pos):
 head,pos=eF(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def eG(bits,pos):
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
dv={"delta":eE,"gamma":eF,"omega":
 eG}
def j6(ids,ns="freq_desc",offset=0):
 ids=list(ids);freq=iw(ids);order=fo(ids,freq,ns)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in hm:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=dv[label](bits,pos)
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
def la(freq,limit=10,mP=False,qm=False,
 ej=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else l4(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=fY(freq);rank={x:i for i,x in enumerate(asc)}
 def r7(x):
  return-rank[x]if qm else rank[x]
 r8=[(freq[x],0,r7(x),x)for x in asc]
 r8.sort(key=lambda t:(t[0],t[1],t[2]))
 if ej:
  queue=sorted(r8,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(r8)
 for _level in range(used,1,-1):
  pS=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];pS.append((a[0]+b[0],1,len(pS),(a,b)))
  merged=r8+pS
  merged.sort(key=lambda t:(t[0],-t[1]if mP else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def rK(ids,limit=10,**kw):
 ids=list(ids);freq=iw(ids)
 lengths,feasible,used=la(freq,limit,**kw);codewords={}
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
n5="\uffffNYT"
def oe(counts,distinct,k5,iD,fd):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fd is not None:
   weight=counts.get(x,0)+(fd or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if iD:
  heap.append((k5,0,n5,len(distinct),("leaf",n5)))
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
def jn(seq,bitstring,distinct,width,kE,k5,
 lg,fd):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rj=(lg or fd is not None or len(counts)<v)
  root,_paths,qI=oe(counts,distinct,k5,rj,
   fd)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==n5:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(kE):
    return False,pos,len(bitstring)-pos
   symbol=kE[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def qK(seq,k5=1.0,lg=False,iE="id_asc",
 jc=False,fB=False,fd=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jc:
  width=l4(v+1)
 else:
  width=l4(v)
 if iE=="first":
  kE=[]
  for x in seq:
   if x not in kE:
    kE.append(x)
 else:
  kE=list(distinct)
 pe={x:i for i,x in enumerate(kE)};counts={};rows=[];lY=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  iX=x in counts;gw=counts.get(x,0)
  if fB:
   counts[x]=gw+1
  rj=(lg or fd is not None or len(counts)<v)
  _root,paths,qI=oe(counts,distinct,k5,rj,
   fd)
  if iX:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fd is not None or iX or fB:
   code=paths[x]
   if iX:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   pM=paths[n5];fixed=format(pe[x],"b").zfill(width)if width else""
   code=pM+fixed;split[0]+=len(pM);split[1]+=width
  if not iX:
   first_bits[x]=len(code)
  cum+=len(code);lY.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,iX,gw,code,len(code),cum))
  if not fB:
   counts[x]=gw+1
 bitstring="".join(lY)
 fc=(lg or fd is not None or len(counts)<v)
 _root,final_paths,final_depths=oe(counts,distinct,k5,
  fc,fd)
 if fB:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=jn(seq,bitstring,distinct,width,
   kE,k5,lg,fd)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def eU(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=l4(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;rh=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,n5,v,nyt))
  rh(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);oK=c1 or c2
   if oK:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    oK))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def jA(seq,i,window,max_len,overlap,i9):
 n=len(seq);oE,best_d=0,0;rx=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=rx if overlap else min(rx,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>oE or(i9 and ell==oE and ell>0):
   oE,best_d=ell,d
   if oE==rx and not i9:
    break
 return oE,best_d
def m7(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,i9=False,gO=True,k0=True,fg=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=l4(v)if v>1 else 0;kL=(1 if gO else 0)+width
 mg=l4(window)if window>1 else 0
 pl=l4(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,qH=jA(seq,i+1,window,max_len,overlap,i9
    )
   if oZ>=ell+1:
    gD=True
  if gD:
   charge=kL;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if k0 else 0)+mg+pl);cum+=charge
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
def fS(seq,order):
 freq=iw(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return fY(freq)
def kT(codes,initial,offset=0,cap=None,oI=None,k1=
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
  out.extend(cur);skip=(k1 is not None and len(prev)>=k1)
  if not skip:
   if cap is not None and oI=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and oI=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def pB(seq,order="sorted",offset=0,cap=None,oI=None,
 k1=None,lF="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=fS(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if k1 is not None and len(w)>=k1:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and oI=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and oI=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,qJ,rC in raw:
  if lF=="fixed_final":
   width=l4(max(2,final_size))
  elif lF=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,l4(vv))
  elif lF=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,l4(rC+1))
  else:
   width=max(1,l4(rC))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,rC),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,rC))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=kT([e[2]for e in emissions],initial,offset=offset,cap=cap,
  oI=oI,k1=k1)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bf(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);lB=limit if feasible else l4(m)
 order={x:i for i,x in enumerate(alphabet)}
 r8=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(r8)
 for _level in range(lB,1,-1):
  pS=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];pS.append((a[0]+b[0],1,len(pS),(a,b)))
  queue=sorted(r8+pS,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def jq(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def gA(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,i9=False,header_mode="primary",ih=4,pD=15,
 o5=False,ko=False,oJ=False,gQ=False,
 b6=None):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if gQ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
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
 if oJ:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bf(freq,alphabet,pD)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=jq(lengths,alphabet)
  pr={x:codes[x]for x in ll_alphabet if x in codes}
  j5={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if o5:
   w_ll=l4(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bf(ll_freq,ll_alphabet,pD)
  if ko:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bf(dist_freq,dist_alphabet,pD)
  pr=jq(ll_lengths,ll_alphabet)
  j5=jq(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif oJ:
  header=3+ih*len(alphabet)
 else:
  kM=(len(ll_alphabet)if b6 is None else
   b6)
  header=(3+ih*kM+ih*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;jL=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   jL.append(pr[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);jL.append(pr[("len",ell)])
   jL.append(j5[arg])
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
 jL.append(pr[("eob",)]);bits="".join(jL)
 rev_ll={c:x for x,c in pr.items()}
 p8={c:x for x,c in j5.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in p8),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in p8:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=p8[hit_d]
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
def cK(seq,pos,e6,mode):
 if mode=="single":
  return 0
 if e6:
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
  if e6:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bs(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def h5(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,i9=False,gv="primary",ny=4,ih=4
 ,header_mode="primary",pD=15,gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if gQ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 gu=[];rJ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rJ.append((start,arg))
  else:
   nF=rJ[0][0]if rJ else start
   gu.append((nF,list(rJ),ell,arg));rJ=[]
 if rJ:
  gu.append((rJ[0][0],list(rJ),0,0))
 n_ctx=bs(gv);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};e6=True
 for _start,lits,_ell,_d in gu:
  for pos1,sym in lits:
   ctx=cK(seq,pos1-1,e6,gv);e6=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bf(lit_freq[c],distinct,64 if pD is
  None else pD)for c in range(n_ctx)]
 mT=[jq(lit_lengths[c],distinct)for c in range(n_ctx)]
 l9=sorted({(len(lits),ell)for _s,lits,ell,_d in gu})
 cmd_alphabet=l9+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in gu:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bf(cmd_freq,cmd_alphabet,64 if pD is
  None else pD)
 l8=jq(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(ny)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*ny;explicit=0;gr=[]
 for _s,_lits,ell,d in gu:
  if not ell:
   gr.append(None)
   continue
  if ny and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;gr.append(sym)
  if ny:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:ny]
 dist_lengths=bf(dist_freq,dist_alphabet,64 if pD
  is None else pD)
 j5=jq(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+ih*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;jL=[]
 for idx,(start,lits,ell,d)in enumerate(gu,1):
  pair=(len(lits),ell);qS=cmd_lengths[pair];jL.append(l8[pair])
  pp=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   pp.append(ln);jL.append(mT[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  oV=0
  if ell:
   sym_d=gr[idx-1];oV=dist_lengths[sym_d]
   jL.append(j5[sym_d]);jZ=start+len(lits)
   for j in range(ell):
    allocated[jZ-1+j]+=(qS+oV)/ell
    covered_counts[seq[jZ-1+j]]+=1
  charge=qS+sum(pp)+oV;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),qS,
   oV,tuple(pp),sum(pp),charge,payload))
  gx=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);gx+=seq[cs-1:cs-1+ell]
  for x in set(gx):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 jL.append(l8[("eob",)]);bits="".join(jL)
 rV={c:x for x,c in l8.items()}
 rW=[{c:x for x,c in codes.items()}for codes in mT]
 p8={c:x for x,c in j5.items()}
 rw=max((len(c)for c in rV),default=0)
 ry=[max((len(c)for c in rev),default=0)for rev in rW]
 pE=max((len(c)for c in p8),default=0)
 def p3(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;oT=[];b0=True
 while True:
  sym,pos2=p3(rV,pos,rw)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if gv=="single":
    ctx=0
   elif b0:
    base=0;ctx=(2*base+(len(decoded)%2)if gv=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if gv=="primary":
     ctx=base
    elif gv=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   b0=False;lit,pos2=p3(rW[ctx],pos,ry[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=p3(p8,pos,pE)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(oT):
     ok=False
     break
    d=oT[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if ny:
    oT=[d]+[x for x in oT if x!=d];oT=oT[:ny]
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
def jt(sm,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 sc=sum(sm.get(x,0)for x in alphabet)
 if rest<=0 or sc<=0:
  return q
 raw={x:rest*sm.get(x,0)/sc for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-sm.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def n4(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,i9=False,ny=3,fse_l=4096,gP="fse",
 ih=4,header_mode="primary",pD=15,gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if gQ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qg=[];rJ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rJ.append((start,arg))
  else:
   nH=rJ[0][0]if rJ else start
   qg.append((nH,list(rJ),ell,arg));rJ=[]
 if rJ:
  qg.append((rJ[0][0],list(rJ),0,0))
 fe=[];iH=[]
 for _s,lits,_ell,_d in qg:
  for pos1,sym in lits:
   fe.append(pos1);iH.append(sym)
 lit_n=len(iH);lit_freq=Counter(iH);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=jt(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,64 if pD is
   None else pD)
  for pos1,sym in zip(fe,iH):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  ix=list(iH);fse_ok=True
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
   x=iH[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fe[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;ix=[]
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
   ix.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and ix==iH and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qg})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qg);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qg if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qg if ell);ring=[]
 ring_hits=[0]*ny;explicit=0;repeat_n=0;lk=[]
 for _s,_lits,ell,d in qg:
  if not ell:
   lk.append(None)
   continue
  if ny and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  lk.append(sym)
  if ny:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:ny]
 k8={s for s in lk if s}
 of_alphabet=([("R",k+1)for k in range(ny)if("R",k+1)in k8
  ]+sorted((s for s in k8 if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in lk if s)
 limit=64 if pD is None else pD
 ll_lengths=bf(ll_freq,ll_alphabet,limit)
 ml_lengths=bf(ml_freq,ml_alphabet,limit)
 of_lengths=bf(of_freq,of_alphabet,limit)
 pr=jq(ll_lengths,ll_alphabet)
 pG=jq(ml_lengths,ml_alphabet)
 pP=jq(of_lengths,of_alphabet)
 b3=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+ih*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*b3)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qe=0;j2=0;jL=[];io=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qg,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=lk[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+io
  if ell:
   jZ=start+ll
   for j in range(ell):
    allocated[jZ-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[jZ-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;j2+=charge
  qe+=ll_len+ml_len+of_len;jL.append(pr[ll])
  if ell:
   jL.append(pG[ell]);jL.append(pP[of_sym])
  jX=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,jX,lit_nb,ll_len,ml_len,
   of_len,charge,j2))
  gx=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gx+=seq[cs-1:cs-1+ell]
  for x in set(gx):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qe+=eob_len;jL.append(pr[("eob",)])
 bits="".join(jL);payload=lit_bits+qe
 rev_ll={c:x for x,c in pr.items()};rev_ml={c:x for x,c in pG.items()}
 rev_of={c:x for x,c in pP.items()}
 def p3(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];mV=list(ix);pos=0;ok=fse_ok;oT=[]
 while ok:
  sym,pos2=p3(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(mV):
   ok=False
   break
  decoded.extend(mV[:ll]);mV=mV[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=p3(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=p3(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(oT):
    ok=False
    break
   d=oT[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if ny:
   oT=[d]+[x for x in oT if x!=d];oT=oT[:ny]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not mV and pos==qe==len(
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
def pv(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,i9=False,gZ=16,gP="fixed",lw=
 8,header_mode="primary",gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 width_v=max(1,l4(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gQ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qg=[];rJ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rJ.append((start,arg))
  else:
   nH=rJ[0][0]if rJ else start
   qg.append((nH,list(rJ),ell,arg));rJ=[]
 if rJ:
  qg.append((rJ[0][0],list(rJ),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qg for _p,sym in lits)
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def mz(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();j2=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qg,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*mz(ll);ml_ext=8*mz(ell-4)if ell else 0
  pQ=gZ if ell else 0
  charge=(lw+ll_ext+ml_ext+pQ+lit_bits);j2+=charge
  split["token"]+=lw;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=pQ;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   jZ=start+ll;per=(lw+ll_ext+ml_ext+pQ)/ell
   for j in range(ell):
    allocated[jZ-1+j]+=per;covered_counts[seq[jZ-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,lw,lit_bits,ll_ext,ml_ext,
   pQ,charge,j2))
  gx=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gx+=seq[cs-1:cs-1+ell]
  for x in set(gx):
   covering_counts[x]+=1
 payload=j2;decoded=[]
 mV=[sym for _s,lits,_e,_d in qg for _p,sym in lits];ok=True
 for _start,lits,ell,d in qg:
  ll=len(lits)
  if ll>len(mV):
   ok=False
   break
  decoded.extend(mV[:ll]);mV=mV[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not mV)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def i7(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,i9=False,mb="cheapest",gP="fixed",
 fk="primary",qn="primary",gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 width_v=max(1,l4(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gQ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mp=[];rJ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rJ.append((start,arg))
  else:
   if rJ:
    mp.append((rJ[0][0],list(rJ),0,0));rJ=[]
   mp.append((start,[],ell,arg))
 if rJ:
  mp.append((rJ[0][0],list(rJ),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mp for _p,sym in lits)
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nK(ll):
  if qn=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def ia(ell,d):
  if mb=="copy2":
   return 24,"copy_2"
  if mb=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fk!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 j2=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(mp,1):
  if lits:
   ll=len(lits);tag=8*nK(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;j2+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    j2))
   gx=[sym for _p,sym in lits]
  else:
   charge,label=ia(ell,d);j2+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,j2))
   gx=seq[start-1:start-1+ell]
  for x in set(gx):
   covering_counts[x]+=1
 payload=j2;decoded=[]
 mV=[sym for _s,lits,_e,_d in mp for _p,sym in lits];ok=True
 for _start,lits,ell,d in mp:
  ll=len(lits)
  if ll>len(mV):
   ok=False
   break
  decoded.extend(mV[:ll]);mV=mV[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not mV)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def pA(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,i9=False,mb="cheapest",gP="fixed",
 header_mode="primary",qn="primary",gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 width_v=max(1,l4(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gQ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mp=[];rJ=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rJ.append((start,arg))
  else:
   if rJ:
    mp.append((rJ[0][0],list(rJ),0,0));rJ=[]
   mp.append((start,[],ell,arg))
 if rJ:
  mp.append((rJ[0][0],list(rJ),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mp for _p,sym in lits)
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nK(ll):
  if qn=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def ia(ell,d):
  if mb=="medium":
   return 24,"medium_copy"
  if mb=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 ky=0
 if header_mode!="excluded":
  ky=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 j2=0
 split={"header":ky//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":ky//2}
 for idx,(start,lits,ell,d)in enumerate(mp,1):
  if lits:
   ll=len(lits);tag=8*nK(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;j2+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    j2))
   gx=[sym for _p,sym in lits]
  else:
   charge,label=ia(ell,d);j2+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,j2))
   gx=seq[start-1:start-1+ell]
  for x in set(gx):
   covering_counts[x]+=1
 payload=j2;decoded=[]
 mV=[sym for _s,lits,_e,_d in mp for _p,sym in lits];ok=True
 for _start,lits,ell,d in mp:
  ll=len(lits)
  if ll>len(mV):
   ok=False
   break
  decoded.extend(mV[:ll]);mV=mV[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=ky+payload;ok=bool(ok and decoded==seq and not mV)
 return{"total":total,"header":ky,"preamble":ky,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def m4(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,i9=False,p4=4,gP="fixed",header_mode=
 "primary",gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 width_v=max(1,l4(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gQ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;kx=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 j2=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];nx= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;gx=[arg]
  else:
   d=arg;pm=l4(ell)
   if p4>0 and d in ring:
    nx=ring.index(d);charge=4+pm;split["rep_match"]+=charge
   else:
    nx= -1;charge=20+pm;split["explicit_match"]+=charge
   if p4>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[p4:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   gx=seq[start-1:start-1+ell]
  j2+=charge
  elements.append((idx,kind,start,ell,d,nx,charge,j2))
  for x in set(gx):
   covering_counts[x]+=1
 payload=j2;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=kx+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":kx,"preamble":kx,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def py(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,i9=False,rX=32,gP="fixed",header_mode=
 "primary",nN=8,gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 width_v=max(1,l4(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gQ:
   raw.append(("literal",i));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<rX):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();j2=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;g4=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+g4;split["control"]+=8;split["literal_payload"]+=g4
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   gx=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,j2+charge))
  else:
   _k,start,d,ell=item
   if ell<=nN:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gx=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,j2+charge))
  j2+=charge
  for x in set(gx):
   covering_counts[x]+=1
 payload=j2;decoded=[];ok=True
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
def m3(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,i9=False,block=8,gP="fixed",header_mode=
 "primary",match_charge=16,gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 width_v=max(1,l4(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gQ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rk=len(raw)
 blocks=(rk+block-1)//block if rk else 0;full_blocks=rk//block
 partial_items=rk%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();j2=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  h3=block if idx<=full_blocks*block else partial_items
  kZ=8.0/h3 if h3 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+kZ
   allocated[start]+=charge;gx=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+kZ;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gx=seq[start:start+ell]
  j2+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),j2 if j2!=int(j2)else int(
   j2)))
  for x in set(gx):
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
def m6(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,i9=False,block=8,gP="fixed",header_mode=
 "primary",match_charge=16,gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 width_v=max(1,l4(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gQ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jA(seq,i,window,max_len,overlap,i9)
  gD=ell<min_match
  if lazy and not gD and i+1<n:
   oZ,_dn=jA(seq,i+1,window,max_len,overlap,i9)
   if oZ>=ell+1:
    gD=True
  if gD:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rk=len(raw)
 blocks=(rk+block-1)//block if rk else 0;full_blocks=rk//block
 partial_items=rk%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();j2=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  h3=block if idx<=full_blocks*block else partial_items
  kZ=8.0/h3 if h3 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+kZ
   allocated[start]+=charge;gx=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+kZ;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gx=seq[start:start+ell]
  j2+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),j2 if j2!=int(j2)else int(
   j2)))
  for x in set(gx):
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
def fR(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def kQ(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,i9=False,block=8,gP="fixed",header_mode=
 "primary",match_charge=16,gQ=False,b4=None):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 width_v=max(1,l4(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if gQ:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=b4 if b4 else fR(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=jA(chunk,i,eff_w,cap,overlap,i9);gD=ell<min_match
   if lazy and not gD and i+1<len(chunk):
    lb2=b4 if b4 else fR(i+1)
    oZ,_dn=jA(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,i9)
    if oZ>=ell+1:
     gD=True
   if gD:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if gP=="huffman":
  lit_lengths=bf(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 dq=[0]*len(chunks)
 for item in raw:
  dq[item[0]]+=1
 blocks=sum((c+block-1)//block for c in dq)
 full_blocks=sum(c//block for c in dq)
 partial_blocks=sum(1 for c in dq if c%block)
 partial_items=dq[-1]%block if dq else 0;oM=Counter()
 h4=[];kF=[]
 for item in raw:
  ci=item[0];g5=oM[ci];oM[ci]+=1;bi=g5//block
  kF.append((ci,bi))
 h0=Counter(kF);block_starts=[];iY=set()
 for item,key in zip(raw,kF):
  if key not in iY:
   iY.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 j2=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 eo=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  kZ=8.0/h0[kF[idx-1]]
  gK=(16.0/dq[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+kZ+gK;allocated[start]+=charge
   gx=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+kZ+gK
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gx=seq[start:start+ell]
  eo[ci]+=base;j2+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),j2 if j2!=int(j2)else
   int(j2)))
  for x in set(gx):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  qN=(dq[ci]+block-1)//block
  eo[ci]+=8*qN+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),dq[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),eo[ci])for ci in range(len(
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
def lP(of,ring,iU):
 if iU and of in ring:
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
 if iU:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def pC(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,i9=False,iU=True,gP=
 "huffman",header_mode="primary",kf=0,gQ=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 pe={x:i for i,x in enumerate(distinct)}
 width_v=max(1,l4(v))if v>1 else 1
 jN=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(jN):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if gQ:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pe[block[i]],None
     ))
    i+=1
    continue
   ell,d=jA(block,i,window,max_len,overlap,i9)
   gD=ell<min_match
   if lazy and not gD and i+1<len(block):
    oZ,_dn=jA(block,i+1,window,max_len,overlap,i9)
    if oZ>=ell+1:
     gD=True
   if gD:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pe[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=lP(d,ring,iU);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 dp=[0]*len(jN)
 for item in raw:
  dp[item[0]]+=1
 gU=[];ek=[];block_headers=[]
 for bi in range(len(jN)):
  items=[r for r in raw if r[0]==bi];na=Counter(r[9]for r in items)
  pn=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=gL(na);ll,_,_=gL(pn)
  gU.append(ml);ek.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   na)+4*len(pn))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();j2=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 en=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and gP=="fixed":
   m9=width_v
  else:
   m9=gU[bi][sym]
  iF=ek[bi][ls]if ls is not None else 0
  ke=extra+(kf if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=m9;split["length_tree"]+=iF
  split["extra_offset"]+=ke;hW=m9+iF+ke
  element_bases.append(hW)
  gK=(block_headers[bi]/dp[bi]if dp[
   bi]else 0.0)
  charge=hW+gK
  if kind=="literal":
   allocated[start]+=charge;gx=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gx=seq[start:start+ell]
  en[bi]+=hW;j2+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),j2 if j2!=int(
   j2)else int(j2)))
  for x in set(gx):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(jN):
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
     if iU:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if iU:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),dp[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),en[bi])for bi in range(len(
  jN)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(jN),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in gU),"length_distinct":sum(
  len(x)for x in ek),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bt(rY):
 bits=bin(rY+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def jO(seq,block_size=4096,sd=True,se=True,sf=True
 ,eq=False,group_size=50,header_mode="primary",ir=
 False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq))
 jN=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];rA=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];gJ=0;j2=0.0;decoded=[];ok=True
 for bi,block in enumerate(jN):
  base=bi*block_size;d9=fY(set(block));sent=i1(block)
  if eq:
   alphabet=[sent]+d9
  else:
   alphabet=d9+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sd:
   ext=block+[sent];order=bE([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   ib=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   ib=[base+j for j in range(len(block))]
  if se:
   mtf=k3(last,alphabet)
  else:
   mtf=[]
  rA.extend(mtf)
  dc=([ln for val,ln in rZ(mtf)if val==0]if se
   else[])
  zero_runs.extend(dc);coded=[]
  if se:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sf:
     rY=1
     while j+rY<len(mtf)and mtf[j+rY]==0:
      rY+=1
     cover=tuple(range(j,j+rY))
     for sym in bt(rY):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=rY
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;h8=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;h8=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if ir:
   width=max(1,l4(h8))if h8>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    h8)}
   lu=0
  else:
   lengths=bf(freq,list(range(h8)),20);lu=5
   pY=lengths[0]
   for sym in range(h8):
    lu+=1+2*abs(lengths[sym]-pY);pY=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(h8))
  groups= -(-len(coded)//group_size);gJ+=groups;fq=3+15+groups
  iA=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  jY=sum(lengths[sym]for sym,_k,_c in coded)
  pR=(iA+fq+lu);block_headers.append(iA)
  block_overheads.append(pR);split["block_header"]+=iA
  split["selector"]+=fq;split["table_header"]+=lu
  split["coded"]+=jY
  per_block.append((bi,len(block),a_size,primary_index,len(
   dc),len(coded),groups,pR+jY))
  spread=(pR+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+pR/len(coded);j2+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),j2 if j2!=int(j2)else
    int(j2)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);nA=set()
   for j in cover:
    pos=ib[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;nA.add(seq[pos])
   for x in nA:
    covering_counts[x]+=1
  if se:
   for j,v in enumerate(mtf):
    if v==0 and ib[j]is not None:
     covered_counts[seq[ib[j]]]+=1
  r8=[sym for sym,_k,_c in coded]
  if ir:
   bitstr="".join(format(sym,"b").zfill(width)for sym in r8)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=jq(lengths,list(range(h8)))
   bitstr="".join(codes[sym]for sym in r8)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=r8 or consumed!=jY:
   ok=False
  if se:
   rB=[];rJ=[]
   for sym in got:
    if sym==eob:
     break
    if sf and sym in(0,1):
     rJ.append(sym)
     continue
    if rJ:
     rY=sum((d+1)*(1<<k)for k,d in enumerate(rJ))
     rB.extend([0]*rY);rJ=[]
    rB.append(0 if sym==0 else sym-1)
   if rJ:
    rY=sum((d+1)*(1<<k)for k,d in enumerate(rJ))
    rB.extend([0]*rY)
   lst=list(alphabet);pk=[]
   for idx in rB:
    x=lst[idx];pk.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   pk=[alphabet[sym]for sym in got if sym!=eob]
  if sd:
   starts={}
   for pos,x in enumerate(sorted(pk,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in pk:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   ma=[];idx=primary_index
   for _ in range(len(pk)):
    ma.append(pk[idx]);idx=lf[idx]
   rS=ma[::-1];lZ=rS[:-1]
   if rS!=ext:
    ok=False
  else:
   lZ=pk
  if lZ!=block:
   ok=False
  decoded.extend(lZ)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(jN),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":rA,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":gJ,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def da(value):
 return 8*(-(-max(1,value.bit_length())//7))
def sn(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,i9=False,p4=4,cz=
 False,b9=True,jT="choice",container_mode=
 "primary",ff=2):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 wlit=max(1,l4(v))if v else 0
 jV=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;j2=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(jV):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=jA(chunk,i,window,max_len,overlap,i9)
   gD=ell<min_match
   if lazy and not gD and i+1<m:
    oZ,_dn=jA(chunk,i+1,window,max_len,overlap,i9)
    if oZ>=ell+1:
     gD=True
   if gD:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];lw=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=ff+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pm=l4(ell)
    if p4>0 and arg in ring:
     slot=ring.index(arg);charge=4+pm;tkind="rep_match"
    else:
     slot= -1;charge=20+pm;tkind="explicit_match"
    if p4>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[p4:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lw+=charge
  props=8 if(b9 or ci==0)else 0;iJ=40+props
  gT=lw+32;fz=24;ew=m*wlit
  if jT=="uncompressed":
   choice="uncompressed"
  elif jT=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if iJ+gT<=fz+
    ew else"uncompressed")
  if cz or ci==0:
   reset="dict+state+props"
  elif b9:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   iA=iJ;g4=gT
  else:
   iA=fz;g4=ew;reset="uncompressed"
  chunk_headers+=iA;chunk_payloads+=g4
  r1=(fz+ew-iA-g4)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iA,g4,r1))
  counts[choice+"_chunk"]+=1;spread=iA/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   j7=32/m
   for t in range(m):
    allocated[base+t]+=j7
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;j2+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,j2))
    element_bases.append(charge);gx=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(gx):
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
   j2+=g4
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    g4,j2))
   element_bases.append(g4)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 jR=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+jR)//8
  )
 varints=(da(1),da(unpadded),da(n)
  )
 mN=8+sum(varints);kD=mN+(-mN)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":jR,"index":kD,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(jV),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dA=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
cH=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
cG=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cb=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cl(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(dA)-1):
  if dA[idx]<=ml<dA[idx+1]:
   return(257+idx,dA[idx],cH[idx])
 return 285,258,0
def bM(of):
 of=min(max(of,1),32768)
 for idx in range(len(cG)-1):
  if cG[idx]<=of<cG[idx+1]:
   return(idx,cG[idx],cb[idx])
 return(29,cG[29],cb[29])
def lN(lengths):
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
def mG(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,i9=False,jM="dynamic",container_mode="primary",
 iL=None,b5=0):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 wlit=max(1,l4(v))if v else 0
 if iL:
  chunks=[seq[i:i+iL]for i in range(0,n,iL)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 j2=0;decoded=[];ok=True;o4=tuple(0 for _ in range(286))
 kl=tuple(0 for _ in range(30));o3=tuple(0 for _ in range(19))
 mB=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iL if iL else 0);m=len(chunk)
  eb=fY(set(chunk))
  sym_of={x:i for i,x in enumerate(eb)};raw=[]
  if jM=="stored":
   raw=[]
  elif jM=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jA(chunk,i,window,max_len,overlap,i9);emit=ell<min_match
    if lazy and not emit and i+1<m:
     oZ,_dn=jA(chunk,i+1,window,max_len,overlap,i9
      )
     if oZ>=ell+1:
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
    ll_freq[cl(ell)[0]]+=1;dist_freq[bM(arg)[0]]+=1
  if jM!="stored":
   ll_freq[256]+=1
  if jM in("dynamic","static"):
   gR=bf(ll_freq,list(range(286)),15)
   ed=bf(dist_freq,list(range(30)),15)
  elif jM=="fixed":
   gR={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ed={x:5 for x in range(30)}
  else:
   gR={x:0 for x in range(286)};ed={x:0 for x in range(30)}
  rp=[gR[x]for x in range(286)]
  mh=[ed[x]for x in range(30)]
  if jM in("dynamic","static"):
   rle=lN(rp+mh);qR=Counter(sym for sym,_t,_e in rle)
   gq=bf(qR,list(range(19)),7)
   table=sum(gq[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jM=="fixed":
   rle=[];gq={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gq={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   o4=tuple(rp);kl=tuple(mh)
   o3=tuple(gq[x]for x in range(19));mB=list(rle)
  lw=0;k2=0;gV=0
  if jM=="stored":
   lw=m*wlit;j2+=lw
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lw,
    j2))
   element_bases.append(lw)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=gR[sym_of[arg]];k2+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cl(ell);dsym,_db,dextra=bM(arg)
     charge=(gR[lsym]+lextra+ed[dsym]+dextra);gV+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gx=chunk[start:start+ell]
     for x in set(gx):
      covering_counts[x]+=1
     for x in gx:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lw+=charge;j2+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     j2))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  o1=(0 if jM=="stored"else gR[256])
  if jM!="stored":
   j2+=o1
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,o1,
    j2))
   element_bases.append(o1);counts["eob"]+=1
  if jM=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lw+o1))%8
  gzip_header=80+b5;trailer=64;fv=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fv=0
  gW=(gzip_header+block_header+fv+lw+
   o1+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=fv;split["tokens"]+=lw;split["eob"]+=o1
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,k2+gV,k2,gV
   ,gzip_header,block_header,fv,lw,o1,padding,
   trailer,gW))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":o4
  ,"dist_lengths":kl,"cl_lengths":o3,"rle":mB,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def n2(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,i9=False,jM="dynamic",container_mode="primary",
 iL=None,b5=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 wlit=max(1,l4(v))if v else 0
 if iL:
  chunks=[seq[i:i+iL]for i in range(0,n,iL)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 j2=0;decoded=[];ok=True;o4=tuple(0 for _ in range(286))
 kl=tuple(0 for _ in range(30));o3=tuple(0 for _ in range(19))
 mB=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iL if iL else 0);m=len(chunk)
  eb=fY(set(chunk))
  sym_of={x:i for i,x in enumerate(eb)};raw=[]
  if jM=="stored":
   raw=[]
  elif jM=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jA(chunk,i,window,max_len,overlap,i9);emit=ell<min_match
    if lazy and not emit and i+1<m:
     oZ,_dn=jA(chunk,i+1,window,max_len,overlap,i9
      )
     if oZ>=ell+1:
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
    ll_freq[cl(ell)[0]]+=1;dist_freq[bM(arg)[0]]+=1
  if jM!="stored":
   ll_freq[256]+=1
  if jM in("dynamic","static"):
   gR=bf(ll_freq,list(range(286)),15)
   ed=bf(dist_freq,list(range(30)),15)
  elif jM=="fixed":
   gR={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ed={x:5 for x in range(30)}
  else:
   gR={x:0 for x in range(286)};ed={x:0 for x in range(30)}
  rp=[gR[x]for x in range(286)]
  mh=[ed[x]for x in range(30)]
  if jM in("dynamic","static"):
   rle=lN(rp+mh);qR=Counter(sym for sym,_t,_e in rle)
   gq=bf(qR,list(range(19)),7)
   table=sum(gq[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jM=="fixed":
   rle=[];gq={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gq={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   o4=tuple(rp);kl=tuple(mh)
   o3=tuple(gq[x]for x in range(19));mB=list(rle)
  lw=0;k2=0;gV=0
  if jM=="stored":
   lw=m*wlit;j2+=lw
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lw,
    j2))
   element_bases.append(lw)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=gR[sym_of[arg]];k2+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cl(ell);dsym,_db,dextra=bM(arg)
     charge=(gR[lsym]+lextra+ed[dsym]+dextra);gV+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gx=chunk[start:start+ell]
     for x in set(gx):
      covering_counts[x]+=1
     for x in gx:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lw+=charge;j2+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     j2))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  o1=(0 if jM=="stored"else gR[256])
  if jM!="stored":
   j2+=o1
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,o1,
    j2))
   element_bases.append(o1);counts["eob"]+=1
  if jM=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lw+o1))%8
  zlib_header=16+b5;trailer=32;fv=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fv=0
  gW=(zlib_header+block_header+fv+lw+
   o1+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=fv;split["tokens"]+=lw;split["eob"]+=o1
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,k2+gV,k2,gV
   ,zlib_header,block_header,fv,lw,o1,padding,
   trailer,gW))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":o4
  ,"dist_lengths":kl,"cl_lengths":o3,"rle":mB,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def qC(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,i9=False,jM="dynamic",container_mode="primary",
 iL=None,b5=0):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 wlit=max(1,l4(v))if v else 0
 if iL:
  chunks=[seq[i:i+iL]for i in range(0,n,iL)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 j2=0;decoded=[];ok=True;o4=tuple(0 for _ in range(286))
 kl=tuple(0 for _ in range(30));o3=tuple(0 for _ in range(19))
 mB=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iL if iL else 0);m=len(chunk)
  eb=fY(set(chunk))
  sym_of={x:i for i,x in enumerate(eb)};raw=[]
  if jM=="stored":
   raw=[]
  elif jM=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jA(chunk,i,window,max_len,overlap,i9);emit=ell<min_match
    if lazy and not emit and i+1<m:
     oZ,_dn=jA(chunk,i+1,window,max_len,overlap,i9
      )
     if oZ>=ell+1:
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
    ll_freq[cl(ell)[0]]+=1;dist_freq[bM(arg)[0]]+=1
  if jM!="stored":
   ll_freq[256]+=1
  if jM in("dynamic","static"):
   gR=bf(ll_freq,list(range(286)),15)
   ed=bf(dist_freq,list(range(30)),15)
  elif jM=="fixed":
   gR={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ed={x:5 for x in range(30)}
  else:
   gR={x:0 for x in range(286)};ed={x:0 for x in range(30)}
  rp=[gR[x]for x in range(286)]
  mh=[ed[x]for x in range(30)]
  if jM in("dynamic","static"):
   rle=lN(rp+mh);qR=Counter(sym for sym,_t,_e in rle)
   gq=bf(qR,list(range(19)),7)
   table=sum(gq[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jM=="fixed":
   rle=[];gq={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gq={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   o4=tuple(rp);kl=tuple(mh)
   o3=tuple(gq[x]for x in range(19));mB=list(rle)
  lw=0;k2=0;gV=0
  if jM=="stored":
   lw=m*wlit;j2+=lw
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lw,
    j2))
   element_bases.append(lw)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=gR[sym_of[arg]];k2+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cl(ell);dsym,_db,dextra=bM(arg)
     charge=(gR[lsym]+lextra+ed[dsym]+dextra);gV+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gx=chunk[start:start+ell]
     for x in set(gx):
      covering_counts[x]+=1
     for x in gx:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lw+=charge;j2+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     j2))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  o1=(0 if jM=="stored"else gR[256])
  if jM!="stored":
   j2+=o1
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,o1,
    j2))
   element_bases.append(o1);counts["eob"]+=1
  if jM=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lw+o1))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=b5 if mi==0 else 0;fv=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   fv=0
  gW=(local_header+central_directory+eocd+extra+block_header+
   fv+lw+o1+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=fv;split["tokens"]+=lw;split["eob"]+=o1
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,k2+gV,k2,gV
   ,local_header,block_header,fv,lw,o1,padding,
   central_directory,eocd,extra,gW))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":o4
  ,"dist_lengths":kl,"cl_lengths":o3,"rle":mB,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if jM=="stored"else 8)}
hv=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def hH(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(hv,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def eR(header):
 return sum(header)
def qo(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kb=None):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if kb:
  chunks=[seq[i:i+kb]for i in range(0,n,kb)]or[[]]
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
 e3=0;ik=0
 if fmt in("pax","longname"):
  e3=1;ik=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 df=0;eW=0;ea=0;iA=0;dg=0
 j2=0;decoded=[];ok=True;gG=None;km=0;pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   ql=m*wlit;data_bytes=dict_bytes+(ql+7)//8;data_bits=ql
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  gn=((data_bytes+511)//512)*512 if data_bytes else 0
  l0=gn-data_bytes
  hdr=hH(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   gG=hdr;km=data_bytes
  iA+=4096;dg+=8*gn;df+=data_bits
  eW+=byte_pad;ea+=l0;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=gn//512
  nn.append((ei,m,fmt,data_mode,m,4096,8*gn,8*l0+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   j2+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 o0=8*512*end_blocks
 subtotal_bytes=512*e3+(512 if e3 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in nn)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 iR=8*record_bytes;ke=8*ik;mv=len(chunks)
 split={"header_name":800*mv,"header_rest":3296*mv,
  "extra_entry":ke,"data_bits":df,"dictionary":8*
  dict_bytes*mv if data_mode=="dictionary"else 0,"byte_padding":
  eW,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in nn)),"end_blocks":o0,"record_padding":
  iR}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=df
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
 checksum=eR(gG)if gG else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":mv,
  "chunk_size":kb or 0,"window":blocking,"per_chunk":tuple(
  nn),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dg,"packed_bytes":
  dg//8,"metadata":{"bytes":total_bytes,"pack":mv,
  "unpack":end_blocks,"files":mv+e3,"name_bytes":len(
  name)},"lit_bits":df,"rep_bits":eW,"exp_bits":
  split["block_padding"],"uncomp_bits":iR,"files":mv+
  e3,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":km,
  "data_blocks_bytes":((km+511)//512)*512 if km else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
fG=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def fK(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def lL(fmt,kz,pI):
 total=kz+pI+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def dS(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def md(seq,fmt="newc",trailer=True,archive_block=512,ng=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kb=None):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if kb:
  chunks=[seq[i:i+kb]for i in range(0,n,kb)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  name=b"x"
 elif ng=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 df=0;eW=0;j2=0;decoded=[];ok=True;pW=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 kn=();km=0;ip=0;eg=0;subtotal_bytes=0
 def ik(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def lS(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=ik(kind)
  hdr,_vals=fK(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=lL(fmt,len(hdr),len(ename));dpad=dS(fmt,len(edata))
  sb=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sb
  subtotal_bytes+=sb;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  lS(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  hdr,vals=fK(name,data_bytes,fmt=fmt,check=check)
  npad=lL(fmt,len(hdr),len(name));dpad=dS(fmt,data_bytes)
  if ei==0:
   kn=vals;km=data_bytes;ip=check;eg=dpad
  ru=6 if fmt!="binary"else 2;split["header_magic"]+=8*ru
  split["header_fields"]+=8*(len(hdr)-ru);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  ig=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=ig
  df+=data_bits;eW+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nn.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 if extra_entry=="hardlink":
  lS("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=fK(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=lL(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  hK=(-subtotal_bytes)%archive_block
 else:
  hK=0
 split["archive_padding"]=8*hK;total=sum(split.values())
 g4=df
 if container_mode=="data_only":
  total=g4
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
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mv=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mv,"chunk_size":kb or 0,"window":archive_block,
  "per_chunk":tuple(nn),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(km+eg),
  "packed_bytes":km+eg,"metadata":{"bytes":
  total_bytes,"pack":mv,"unpack":1 if trailer else 0,"files":
  mv+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":df,"rep_bits":eW,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  mv+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":ip,"check_hex":"%08x"%ip,
  "data_bytes":km,"data_padded_bytes":km+eg,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":hK,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":kn,
  "header_hex":tuple("%08x"%x for x in kn),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":nn[0][5]//8 if nn else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
je=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
lJ=b"!<arch>\n";dw=b"!<thin>\n"
def jo(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def fI(data_bytes):
 return data_bytes%2
def qL(seq,fmt="primary",ng="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kb=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if kb:
  chunks=[seq[i:i+kb]for i in range(0,n,kb)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="x/"
 elif ng=="no_slash":
  member_name="identifiers"
 elif ng=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 df=0;eW=0;j2=0;decoded=[];ok=True;pW=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 kn=();e7=();km=0;eg=0;kg=()
 e4=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def lT(i8):
  nonlocal kg,e4
  hdr,vals,renders=jo("//",len(i8),mtime=mtime,uid=uid,
   gid=gid)
  dpad=fI(len(i8));sb=60+len(i8)+dpad
  split["extra_member"]+=8*sb;counts["extra_member"]+=1;kg=vals
  e4=renders
 if fmt=="gnu"or ng=="long":
  lT((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=jo("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;kg=vals
  e4=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
   name_field="#1/11";lq=data_bytes+11;split["extra_member"]+=88
   dpad=fI(lq)
  elif fmt=="gnu"or ng=="long":
   name_field="/0";lq=data_bytes;dpad=fI(data_bytes)
  else:
   name_field=member_name;lq=data_bytes;dpad=fI(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=jo(name_field,lq,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   kn=vals;e7=renders;km=data_bytes;eg=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;df+=data_bits
  eW+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  nn.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 total=sum(split.values());g4=0 if fmt=="thin"else df
 if container_mode=="data_only":
  total=g4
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
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mv=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mv,"chunk_size":kb or 0,"window":68,"per_chunk":tuple(
  nn),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else km)+
  eg),"packed_bytes":(0 if fmt=="thin"else km)+
  eg,"metadata":{"bytes":total_bytes,"pack":mv,
  "unpack":extra_n,"files":mv+extra_n,"name_bytes":len(member_name
  )},"lit_bits":df,"rep_bits":eW,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":mv+
  extra_n,"extra_n":extra_n,"archive_blocks":mv+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":km,"check_hex":str(
  km).ljust(10),"data_bytes":km,"data_padded_bytes":
  km+eg,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":eg,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":kn,
  "header_hex":e7,"trailer_vals":kg,"trailer_hex":
  e4,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dE=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
cI=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def lR(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def fX(value):
 return len(lR(value))
def jE(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def jD(fields):
 size=len(fields);body=lR(size)+fields;crc=jE(body)
 return crc.to_bytes(4,"little")+body,crc,size
def c4(solid=False):
 fields=(lR(1)+lR(0)+lR(1 if solid else 0))
 return jD(fields)
def dY():
 fields=(lR(5)+lR(0)+lR(0))
 return jD(fields)
def cZ(name,data_bytes,qv=None):
 if qv is None:
  qv=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,qv,32,0,2,len(name_b))
 fields=b"".join(lR(x)for x in vals)+name_b;block,crc,size=jD(fields)
 renders=tuple(tuple(lR(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",fX(size)),("type",1),(
  "header_flags",1),("data_size",fX(data_bytes)),("file_flags",
  1),("unpacked_size",fX(qv)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",fX(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def p1(seq,rar4=False,solid=False,extra_block=None,ng=
 "primary",container_mode="primary",data_mode="wlit",kb=None,
 fu=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if kb or fu:
  size=kb or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="x"
 elif ng=="long":
  member_name="a"*101
 elif ng=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 df=0;eW=0;j2=0;decoded=[];ok=True;pW=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 im={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*im[extra_block];counts["extra_member"]+=1
 first={};sk=len(chunks)if fu else 1;nE=7 if rar4 else 8
 kW=13 if rar4 else 8;split["signature"]+=8*nE*sk
 split["main_header"]+=8*kW*sk;split["end_header"]+=64*sk
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  directory=ng=="directory";stored=0 if directory else data_bytes
  qv=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=cZ(member_name,stored,
   qv)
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
  df+=data_bits;eW+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nn.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 total=sum(split.values())
 g4=0 if ng=="directory"else df
 if container_mode=="data_only":
  total=g4
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  mm=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in mm)
  for k in mm:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mv=len(chunks);total_bytes=total//8
 main_block,main_crc,kY=c4(solid)
 ms,q6,mt=dY()
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mv,"chunk_size":(kb or 4096)if(kb or
  fu)else 0,"window":51,"per_chunk":tuple(nn),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":mv,"unpack":extra_n,
  "files":mv+extra_n,"name_bytes":len(member_name)},"lit_bits":
  df,"rep_bits":eW,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":mv+extra_n,"extra_n"
  :extra_n,"archive_blocks":mv+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  lR(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+mv+extra_n+(2*(sk-1)if fu else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,kY,q6,mt),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,mt,q6),
  "trailer_hex":tuple(tuple(lR(x))for x in(5,0,0)),"magic":
  cI if rar4 else dE,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dx=tuple(b"MSCF")
def on(value):
 return int(value).to_bytes(2,"little")
def oo(value):
 return int(value).to_bytes(4,"little")
def oH(seq,fy=0,reserved_area=False,np=False,
 set_id=0,mM=0,ng="primary",container_mode="primary",
 data_mode="wlit",kb=None,it=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb or it
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="x"
 elif ng=="long":
  member_name="a"*101
 elif ng=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=ng=="directory";files=len(chunks)
 folders=files if it else 1
 ik=12 if reserved_area else 24 if np else 0
 extra_n=1 if reserved_area else 2 if np else 0
 flags=0x0004 if reserved_area else 0x0003 if np else 0
 coff_files=36+ik+8*folders;gp=16+len(member_name)+1
 data_start=coff_files+gp*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nn=[];jU=[];df=0
 eW=0;j2=0;decoded=[];ok=True;pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  df+=data_bits;eW+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nn.append((ei,m,"cab",data_mode,m,8*gp,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 total_blocks=sum(r["blocks"]for r in jU)
 hg=sum(r["stored"]for r in jU)
 total_bytes=data_start+hg+8*total_blocks;folder_starts=[]
 cursor=data_start
 if it:
  for row in jU:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bp=[r["blocks"]for r in jU]if it else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if np else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else df,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":eW}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());g4=0 if directory else df
 if container_mode=="data_only":
  total=g4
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
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0]
 iq=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,mM,folder_starts[0],total_blocks,fy,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(oo(total_bytes)),tuple(oo(
  coff_files)),tuple(oo(folder_starts[0])),tuple(on(
  total_blocks)),tuple(on(fy)),tuple(oo(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(nn)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(oo(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hg,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,iq,iq,first["blocks"]),
  "trailer_hex":(tuple(oo(0)),tuple(on(iq)),tuple(
  on(iq))),"magic":dx,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":gp,
  "trailer_padded":8,"member_name":member_name,"end_magic":(fy
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bp),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
qF=(0x60,0xEA)
def ol(value):
 return int(value).to_bytes(2,"little")
def om(value):
 return int(value).to_bytes(4,"little")
def oj(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def oB(seq,method=0,mC=None,extended=False,db=0
 ,file_comment=0,ng="primary",container_mode="primary",data_mode=
 "wlit",kb=None):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="x"
 elif ng=="long":
  member_name="a"*101
 elif ng=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 ga="identifiers.arj";directory=ng=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);kX={"volume":0x04,"chapter":0x08}.get(mC,0)
 file_flags=0x01 if mC=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if db else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(ga)+1+db+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nn=[];jU=[];df=0
 eW=0;j2=0;decoded=[];ok=True;pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  df+=data_bits;eW+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nn.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 hg=sum(r["stored"]for r in jU)
 total_bytes=main_block+files*file_block+hg+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(ga),"main_name_nul":8
  ,"main_comment":8*db,"main_comment_nul":8,"main_crc":32,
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
  directory else df,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":eW,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());g4=0 if directory else df
 if container_mode=="data_only":
  total=g4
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
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0];archive_blocks=files+2
 kV=(ol(0xEA60)+ol(30)+bytes([30,11,1,2,kX,0,
  2,0])+om(0)+om(0)+om(total_bytes)+om(0)+
  ol(0)+ol(0)+bytes([0,0]))
 assert len(kV)==34
 main_crc=oj(kV+ga.encode()+b"\x00"+b"c"*
  db+b"\x00")
 ki=(ol(0xEA60)+ol(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+om(0)+om(first["stored"])+
  om(first["stored"])+om(oj(first["payload"]))+ol
  (0)+ol(0x20)+ol(0))
 assert len(ki)==34
 file_crc=oj(ki+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,kX,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  oj(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(kV),tuple(ga.encode()),(0,),tuple(
  om(main_crc)),tuple(ki),tuple(member_name.encode()),(0,),
  tuple(om(file_crc)),tuple(ol(0xEA60)+ol(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(nn),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(om(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hg,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,kX,file_flags),"trailer_hex":(
  tuple(ol(0xEA60)),tuple(ol(0)),tuple(om(main_crc))),
  "magic":qF,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,kX,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
hu="-lh0-"
def ot(value):
 return int(value).to_bytes(2,"little")
def ou(value):
 return int(value).to_bytes(4,"little")
def jz(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def eJ(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def po(seq,method="-lh0-",level=1,e2=None,ng=
 "primary",container_mode="primary",data_mode="wlit",kb=None):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="x"
 elif ng=="long":
  member_name="a"*101
 elif ng=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=ng=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=eJ(e2)
 extra_n=1 if e2 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 b7=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 jU=[];df=0;eW=0;j2=0;decoded=[];ok=True
 pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  df+=data_bits;eW+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nn.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 hg=sum(r["stored"]for r in jU)
 total_bytes=files*header_block+hg+1;rg=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rg*files,"os_id":8*rg*files,"extended_size":16*rg*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else df,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":eW,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());g4=0 if directory else df
 if container_mode=="data_only":
  total=g4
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
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0];archive_blocks=files+1
 crc16=jz(first["payload"])
 body=(method.encode()+ou(first["stored"])+ou(first["stored"]
  )+ou(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(ot(crc16)+b"U"+ot(len(extended_data)))
 assert len(body)==b7;checksum=sum(body)%256
 lq=(ot(b7)if level==2 else bytes([
  b7]))
 header_bytes=(lq+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(b7,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(lq),(checksum,),tuple(method.encode()),tuple(
  ou(first["stored"])),tuple(member_name.encode()),tuple(ot(
  crc16)),(0x55,)if level else(),tuple(ot(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(nn),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hg,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  ot(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
hp=2;ho=0x1A
def oh(value):
 return int(value).to_bytes(2,"little")
def oi(value):
 return int(value).to_bytes(4,"little")
def jp(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def oA(seq,method=2,ng="primary",container_mode="primary",
 data_mode="wlit",kb=None):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="x"
 elif ng=="long13":
  member_name="a"*13
 elif ng=="truncated":
  member_name=("a"*101)[:13]
 elif ng=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kh=member_name[:13];rF=13-len(kh)
 directory=ng=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nn=[];jU=[];df=0
 eW=0;j2=0;decoded=[];ok=True;pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  df+=data_bits;eW+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nn.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 hg=sum(r["stored"]for r in jU)
 total_bytes=files*header_block+hg+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kh)*
  files,"nul_padding":8*rF*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else df,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":eW,
  "end_marker":16}
 total=sum(split.values());g4=0 if directory else df
 if container_mode=="data_only":
  total=g4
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
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0];archive_blocks=files+1
 crc16=jp(first["payload"]);field=kh.encode()+bytes(rF)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+oi(first["stored"])+
  oh(0x0021)+oh(0)+oh(crc16)+oi(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kh,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kh),rF,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(oi(first["stored"
  ])),tuple(oh(0x0021)),tuple(oh(crc16)),tuple(oi(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(nn),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hg,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,rF,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(oh(crc16))),"magic":(
  0x1A,method),"namesize":len(kh),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kh),rF),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
hw=0;od=0xFDC4A7DC
def ox(value):
 return int(value).to_bytes(2,"little")
def oy(value):
 return int(value).to_bytes(4,"little")
def jH(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def jI(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qD(seq,method=0,ng="primary",container_mode="primary",
 data_mode="wlit",kb=None,db=0,e0=0,
 sj=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="x"
 elif ng=="long13":
  member_name="a"*13
 elif ng=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kh=member_name[:13];rF=13-len(kh);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if db else 0)+(1 if e0 else 0)+(1 if
  sj else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nn=[];jU=[];df=0
 eW=0;j2=0;decoded=[];ok=True;pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  df+=data_bits;eW+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nn.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 hg=sum(r["stored"]for r in jU)
 ik=db+files*(e0+sj)
 total_bytes=archive_block_bytes+db+files*header_block+ik\
  -db+hg
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kh)*files,
  "nul_padding":8*rF*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  ik,"data_bits":0 if directory else df,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":eW}
 total=sum(split.values());g4=0 if directory else df
 f9=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 ka=tuple(k for k in split if k not in f9 and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=g4
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in f9)
  for k in f9:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in ka)
  for k in ka:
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
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0];archive_blocks=files+1
 crc16=jH(first["payload"]);field=kh.encode()+bytes(rF)
 assert len(field)==13;first_offset=archive_block_bytes+db;offsets=[]
 pos=first_offset
 for r in jU:
  offsets.append(pos);pos+=header_block+sj+e0+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=jH(first["payload"])
 crc32=jI(first["payload"])
 bm=archive_block_bytes if db else 0
 b2=(offsets[0]+header_block+sj if e0 else
  0)
 next_offset=offsets[1]if files>1 else 0
 eV=(oy(od)+oy(first_offset)+oy(0)+
  bytes([2,10])+oy(bm)+ox(db)+
  bytes(12)+bytes(2))
 assert len(eV)==34
 ig=(oy(od)+oy(next_offset)+oy(offsets[0
  ])+ox(0x0021)+ox(0)+ox(crc16)+oy(first["stored"
  ])+oy(first["stored"])+bytes([2,10,deleted,0])+oy(
  b2)+ox(e0)+field+bytes([sj,0])+
  oy(crc32)+bytes(1))
 assert len(ig)==header_block;header_bytes=eV+ig
 checksum=crc16
 header_vals=(od,first_offset,0,2,10,bm,
  db,12,od,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,b2,
  e0,kh,sj,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kh),rF,13,method)
 header_hex=(tuple(oy(od)),tuple(oy(first_offset)),
  tuple(oy(0)),(2,),(10,),tuple(oy(bm)),
  tuple(ox(db)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (oy(od)),tuple(oy(next_offset)),tuple(oy(
  offsets[0])),tuple(ox(0x0021)),tuple(ox(0)),tuple(ox(
  crc16)),tuple(oy(first["stored"])),tuple(oy(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(oy(b2)),tuple(
  ox(e0)),tuple(field),(sj,),(0,),tuple(oy(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(nn),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,rF,files)
  ,"trailer_hex":((0,),tuple(field),tuple(ox(crc16))),"magic":(
  od,),"namesize":len(kh),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kh),rF),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jj=b"PACK"
def ov(value):
 return int(value).to_bytes(4,"little")
def pU(seq,ng="primary",container_mode="primary",data_mode=
 "wlit",kb=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="x"
 elif ng=="long56":
  member_name="a"*56
 elif ng=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kh=member_name[:56];rF=56-len(kh);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 jU=[];df=0;eW=0;j2=0;decoded=[];ok=True
 pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  df+=data_bits;eW+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nn.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 hg=sum(r["stored"]for r in jU);ik=0
 total_bytes=archive_block_bytes+hg+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kh)*files,"nul_padding":8*rF*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  df,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":eW}
 total=sum(split.values());g4=df
 f9=("magic","directory_offset","directory_length")
 ka=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=g4
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in f9)
  for k in f9:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ka)
  for k in ka:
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
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0];archive_blocks=files+1
 field=kh.encode()+bytes(rF);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in jU:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in jU:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 eV=(jj+ov(dir_offset)+ov(dir_length))
 assert len(eV)==12
 ig=(field+ov(offsets[0])+ov(first["stored"]))
 assert len(ig)==header_block;header_bytes=eV+ig
 header_vals=("PACK",dir_offset,dir_length,kh,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kh),rF,56,0,layout,data_mode)
 header_hex=(tuple(jj),tuple(ov(dir_offset)),tuple(ov
  (dir_length)),tuple(field),tuple(ov(offsets[0])),tuple(ov(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(nn),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rF,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kh),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kh),rF),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
jl=b"PWAD"
def ow(value):
 return int(value).to_bytes(4,"little")
def qx(seq,ng="primary",kU="primary",container_mode=
 "primary",data_mode="wlit",kb=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="X"
 elif ng=="lower":
  member_name="identifi"
 elif ng=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kh=member_name[:8];rF=8-len(kh)
 magic=b"IWAD"if kU=="iwad"else jl;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 jU=[];df=0;eW=0;j2=0;decoded=[];ok=True
 pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  df+=data_bits;eW+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nn.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 hg=sum(r["stored"]for r in jU);ik=0
 total_bytes=archive_block_bytes+hg+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kh)*files,"nul_padding":8*
  rF*files,"extra_entry":0,"data_bits":df,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  eW}
 total=sum(split.values());g4=df
 f9=("magic","numlumps","infotableofs")
 ka=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=g4
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in f9)
  for k in f9:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ka)
  for k in ka:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0];archive_blocks=files+1
 field=kh.encode()+bytes(rF);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in jU:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in jU:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 eV=(magic+ow(files)+ow(dir_offset))
 assert len(eV)==12
 ig=(ow(offsets[0])+ow(first["stored"])+field)
 assert len(ig)==header_block;header_bytes=eV+ig
 header_vals=(magic.decode(),files,dir_offset,kh,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kh),rF,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(ow(files)),tuple(ow(
  dir_offset)),tuple(ow(offsets[0])),tuple(ow(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(nn),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rF,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kh),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kh),rF),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dz=b"KenSilverman"
def op(value):
 return int(value).to_bytes(4,"little")
def o8(seq,ng="primary",qi="primary",container_mode=
 "primary",data_mode="wlit",kb=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="X.DAT"
 elif ng=="lower":
  member_name="identifi.dat"
 elif ng=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kh=member_name[:12];rF=12-len(kh)
 signature=b"kensilverman"if qi=="lower_sig"else dz;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 jU=[];df=0;eW=0;j2=0;decoded=[];ok=True
 pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  df+=data_bits;eW+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nn.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 hg=sum(r["stored"]for r in jU);ik=0
 total_bytes=archive_block_bytes+hg+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kh)*files
  ,"nul_padding":8*rF*files,"size":32*files,"extra_entry":0,
  "data_bits":df,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":eW}
 total=sum(split.values());g4=df
 f9=("signature","numfiles");ka=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=g4
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in f9)
  for k in f9:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ka)
  for k in ka:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0];archive_blocks=files+1
 field=kh.encode()+bytes(rF);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in jU:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in jU:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 eV=(signature+op(files));assert len(eV)==16
 ig=(field+op(first["stored"]));assert len(ig)==header_block
 header_bytes=eV+ig
 header_vals=(signature.decode(),files,dir_offset,kh,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kh),rF,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(op(files)),tuple(op(
  dir_offset)),tuple(field),tuple(op(first["stored"])),tuple(
  op(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(nn),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rF,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kh),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kh),rF),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dB=b"DHF"
def oq(value):
 return int(value).to_bytes(4,"little")
def pb(seq,ng="primary",qi="primary",container_mode=
 "primary",data_mode="wlit",kb=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 size=kb
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if ng=="short":
  member_name="X.DAT"
 elif ng=="lower":
  member_name="identifiers.d"
 elif ng=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kh=member_name[:13];rF=13-len(kh)
 signature=b"dhf"if qi=="lower_sig"else dB;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nn=[]
 jU=[];df=0;eW=0;j2=0;decoded=[];ok=True
 pW=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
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
  jU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  df+=data_bits;eW+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nn.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
   elements.append((len(elements)+1,ei,"literal",pW+t+1,1,(x,index[
    x]),charge,j2))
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
  pW+=m
 hg=sum(r["stored"]for r in jU);ik=0
 total_bytes=archive_block_bytes+hg+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kh)*files
  ,"nul_padding":8*rF*files,"size":32*files,"extra_entry":0,
  "data_bits":df,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":eW}
 total=sum(split.values());g4=df
 f9=("signature","numfiles");ka=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=g4
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in f9)
  for k in f9:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ka)
  for k in ka:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-g4
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=jU[0];archive_blocks=files+1
 field=kh.encode()+bytes(rF);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in jU:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in jU:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 eV=(signature+oq(files));assert len(eV)==7
 ig=(field+oq(first["stored"]));assert len(ig)==header_block
 header_bytes=eV+ig
 header_vals=(signature.decode(),files,dir_offset,kh,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kh),rF,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oq(files)),tuple(oq(
  dir_offset)),tuple(field),tuple(oq(first["stored"])),tuple(
  oq(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  g4,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(nn),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hg,"packed_bytes":hg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":df,"rep_bits":
  eW,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rF,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kh),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kh),rF),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ht=b"(This file must be converted with BinHex 4.0)"
eA=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(eA)==64;assert len(ht)==45
def jv(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def cR(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def fP(data):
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
def jw(data,qd):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qd and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pd(seq,hM="primary",line_mode="lf",wrap=64,ng=
 "primary",nP="primary",fp="empty",qc="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if ng=="short":
  member_name="X.DAT"
 elif ng=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 nO="BINA"if nP=="bina_muse"else"TEXT"
 qV="MUSE"if nP=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 p6=payload if fp=="copy"else b"";name_bytes=member_name.encode()
 kA=(bytes([len(name_bytes)])+name_bytes+bytes([0])+nO.
  encode()+qV.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(p6).to_bytes(4,"big"))
 ku=jv(kA);oS=jv(payload)
 g8=jv(p6);header=kA+ku.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+oS.to_bytes(2,"big")+p6+g8.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=kA+payload+p6
 else:
  binary=(header+payload+oS.to_bytes(2,"big")+p6+g8
   .to_bytes(2,"big"))
 gk=len(binary)
 if qc=="run":
  rle,escaped=fP(binary)
 else:
  rle,escaped=cR(binary)
 nz=len(rle);encoded_chars=(8*nz+5)//6
 pT=encoded_chars*6-8*nz
 acc=int.from_bytes(rle,"big")<<pT if nz else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(eA[(acc>>shift)&63])
 q5="".join(chars).encode();assert len(q5)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[q5[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 kI=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=ht
 if hM in("no_banner","banner_excluded"):
  hN=b"";hL=0;d8=0
 elif hM=="banner_no_lf":
  hN=banner;hL=8*len(banner);d8=0
 else:
  hN=banner+eol;hL=8*len(banner);d8=8*len(eol)
 if hM=="colons_lfs_excluded":
  text=banner+q5
  split={"banner":hL,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(hN+b":"+body+b":"+eol)
  split={"banner":hL,"banner_lf":d8,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*kI,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if hM not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if hM=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif hM=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if hM!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=q5:
   ok=False
  rev={c:i for i,c in enumerate(eA)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if pT and value&((1<<pT)-1):
   ok=False
  qb=(value>>pT).to_bytes(nz,"big")if nz else b""
  if qb!=rle:
   ok=False
  hX=jw(qb,qc=="run")
  if hX!=binary:
   ok=False
  if container_mode=="no_header":
   fork=hX[:data_bytes]if hX else b""
   rest=hX[data_bytes:]if hX else b""
   if len(rest)!=4+len(p6):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=oS:
    ok=False
   elif rest[2:2+len(p6)]!=p6:
    ok=False
   elif int.from_bytes(rest[2+len(p6):],"big")!=g8:
    ok=False
  elif container_mode=="no_crcs":
   fork=hX[len(kA):len(kA)+data_bytes]if hX else b""
   if hX[:len(kA)]!=kA:
    ok=False
  else:
   if hX[:len(header)]!=header:
    ok=False
   fork=hX[len(header):len(header)+data_bytes]if hX else b""
   tail=hX[len(header)+data_bytes:]if hX else b""
   if len(tail)!=4+len(p6):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=oS:
    ok=False
   elif tail[2:2+len(p6)]!=p6:
    ok=False
   elif int.from_bytes(tail[2+len(p6):],"big")!=g8:
    ok=False
   if jv(kA)!=ku:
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
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(ht.decode(),member_name,0,nO,qV,0,
  data_bytes,len(p6),ku,oS,g8,gk,
  nz,escaped,encoded_chars,kI,pT,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(nO.encode()),tuple(qV.
  encode()),tuple(ku.to_bytes(2,"big")),tuple(oS.to_bytes(2
  ,"big")),tuple(g8.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(p6)),("encoded_chars",encoded_chars),("lines"
  ,kI))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":nn,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*nz,"packed_bytes":nz,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":iA,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gk,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gk,"archive_pad_bytes":pT,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(ku,oS,
  g8,escaped),"trailer_hex":(tuple(ku.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(ht.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  kI,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":q5}
def bX(data,n0):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if n0=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def bW(chars,n0):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if n0=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qw(seq,no="644",ng="primary",line_mode="lf",
 n0="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if ng=="short":
  member_name="X.DAT"
 elif ng=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=no;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iC=f"begin {perm} {member_name}";iB=iC.encode()+eol
 nZ=b"`"if n0=="backtick"else b" ";zero_line=nZ+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 k4=len(chunks);eZ=[];mE=0;space_count=0;j4=[]
 for chunk in chunks:
  enc,pad,spaces=bX(chunk,n0);mE+=pad
  space_count+=spaces;eZ.append(enc)
  if container_mode=="length_excluded":
   j4.append(enc)
  else:
   j4.append(bytes([32+len(chunk)])+enc)
 q5=b"".join(eZ);encoded_chars=len(q5)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 pJ=container_mode in("no_header_end","header_end_excluded")
 kp=b""if pJ else iB;kq=b""if pJ else end_line
 body=b"".join(line+eol for line in j4)
 text=kp+body+zero_line+kq
 split={"header":0 if pJ else 8*len(iC),"header_lf":0 if
  pJ else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*k4,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*k4,"zero_line":8*len(zero_line),
  "end_line":0 if pJ else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  g3=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=nZ:
    length=raw[0]-32;q4=4*((length+2)//3)
    jS=bW(raw[1:1+q4],n0)
    if jS is None or length<1:
     ok=False
     break
    parts.append(jS[:length]);raw=raw[1+q4:]
   if raw!=nZ:
    ok=False
   g3=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=nZ:
    ok=False;de=lines
   else:
    de=lines[:-1]
   if len(de)!=k4:
    ok=False
   parts=[]
   for line in de:
    if container_mode=="length_excluded":
     jS=bW(line,n0)
     if jS is None:
      ok=False;jS=b""
     parts.append(jS)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     jS=bW(line[1:],n0)
     if jS is None:
      ok=False;jS=b""
     parts.append(jS[:length])
   g3=b"".join(parts)
   if container_mode=="length_excluded":
    g3=g3[:data_bytes]
  if g3!=payload:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"uue",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,int(perm),n0,chunk_size,
  data_bytes,k4,len(iB),encoded_chars,mE,byte_pad
  ,len(text),k4,k4,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iC.encode()),tuple(nZ),tuple(b"end"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("chunks",
  k4),("encoded_chars",encoded_chars),("length_chars",k4)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nn,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mE,"archive_pad_bytes":mE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(k4,encoded_chars,mE,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"crc32":0,
  "archive_block_bytes":len(iB)+len(zero_line)+len(end_line),
  "dir_offset":len(iB),"dir_length":k4,"offsets":(len(
  iB),),"header_bytes":iB,"uue_text":text,"uue_data":
  payload,"uue_encoded":q5}
fD=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def bZ(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jd=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jd+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(fD[group])
 return bytes(out),pad,jd
def bY(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in fD:
    group=fD.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qz(seq,no="644",ng="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if ng=="short":
  member_name="X.DAT"
 elif ng=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=no;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iC=f"begin {perm} {member_name}";iB=iC.encode()+eol
 nZ=b" "if alphabet_mode=="uue"else b"+";zero_line=nZ+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 k4=len(chunks);eZ=[];mE=0;zero_count=0;j4=[]
 for chunk in chunks:
  enc,pad,zeros=bZ(chunk,alphabet_mode);mE+=pad
  zero_count+=zeros;eZ.append(enc)
  if container_mode=="length_excluded":
   j4.append(enc)
  else:
   if alphabet_mode=="uue":
    iG=bytes([32+len(chunk)])
   else:
    iG=fD[len(chunk):len(chunk)+1]
   j4.append(iG+enc)
 q5=b"".join(eZ);encoded_chars=len(q5)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 pJ=container_mode in("no_header_end","header_end_excluded")
 kp=b""if pJ else iB;kq=b""if pJ else end_line
 body=b"".join(line+eol for line in j4)
 text=kp+body+zero_line+kq
 split={"header":0 if pJ else 8*len(iC),"header_lf":0 if
  pJ else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*k4,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*k4,"zero_line":8*len(zero_line),
  "end_line":0 if pJ else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  g3=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=nZ:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in fD:
     length=fD.index(raw[0])
    else:
     length= -1
    q4=4*((length+2)//3)
    jS=bY(raw[1:1+q4],alphabet_mode)
    if jS is None or length<1:
     ok=False
     break
    parts.append(jS[:length]);raw=raw[1+q4:]
   if raw!=nZ:
    ok=False
   g3=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=nZ:
    ok=False;de=lines
   else:
    de=lines[:-1]
   if len(de)!=k4:
    ok=False
   parts=[]
   for line in de:
    if container_mode=="length_excluded":
     jS=bY(line,alphabet_mode)
     if jS is None:
      ok=False;jS=b""
     parts.append(jS)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in fD:
      length=fD.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     jS=bY(line[1:],alphabet_mode)
     if jS is None:
      ok=False;jS=b""
     parts.append(jS[:length])
   g3=b"".join(parts)
   if container_mode=="length_excluded":
    g3=g3[:data_bytes]
  if g3!=payload:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"xxe",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,k4,len(iB),encoded_chars,mE,byte_pad
  ,len(text),k4,k4,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iC.encode()),tuple(nZ),tuple(b"end"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("chunks",
  k4),("encoded_chars",encoded_chars),("length_chars",k4)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nn,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mE,"archive_pad_bytes":mE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(k4,encoded_chars,mE,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"crc32":0,
  "archive_block_bytes":len(iB)+len(zero_line)+len(end_line),
  "dir_offset":len(iB),"dir_length":k4,"offsets":(len(
  iB),),"header_bytes":iB,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":q5,"xxe_alphabet":fD}
def f8(payload,line_size,ii,container_mode):
 oO={0,10,13,61}
 if ii=="tab":
  oO=oO|{9}
 emitted=bytearray();nR=0;q9=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;oC=len(emitted)%line_size==0
  kJ=(oC and c in(32,46)and ii!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);nR+=1
  elif c in oO or kJ:
   emitted.append(61);emitted.append((c+64)%256);q9+=1
   if kJ and c not in oO:
    line_start_escapes+=1
  else:
   emitted.append(c);nR+=1
 return(bytes(emitted),nR,q9,line_start_escapes)
def a9(emitted,container_mode):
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
def nX(seq,line_size=128,ng="primary",line_mode="crlf",
 ii="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=fY(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,l4(v))if v else 0
 if ng=="short":
  member_name="X.DAT"
 elif ng=="lower":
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
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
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
  iC=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  iC=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 iv=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  iv+=f" pcrc32={crc32:08x}"
 iB=iC.encode()+eol;iu=iv.encode()+eol
 emitted,nR,q9,line_start_escapes=f8(payload,
  line_size,ii,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"unescaped_bytes":8*nR,
  "escape_introducers":8*(q9-line_start_escapes),"escaped_bytes":8*(
  q9-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*ni,"footer":0 if pJ else 8
  *len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   if f"size={data_bytes}"not in iC:
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   if f"crc32={crc32:08x}"not in iv:
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;nw=len(emitted)
   while nw>0:
    take=min(line_size,nw);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);nw-=take
   if pos!=len(raw):
    ok=False
   gE=b"".join(parts)
  elif not eol:
   gE=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gE=b"".join(rows)
  if gE!=emitted:
   ok=False
  g3=a9(gE,container_mode)
  if g3 is None:
   ok=False;g3=b""
  if g3!=payload:
   ok=False
  if binascii.crc32(g3)&0xFFFFFFFF!=crc32:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"yenc",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,ii,line_size,
  data_bytes,ni,len(iB),len(emitted),q9,byte_pad,len
  (text),nR,ni,len(emitted),len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"=yend"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("emitted_bytes",len(emitted)),("escape_count",q9),(
  "text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*q9,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+q9,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+q9,"archive_pad_bytes":q9,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(emitted),q9,
  line_start_escapes),"trailer_hex":(tuple(iu),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(iB),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(iB),
  "main_block":len(iB),"file_block":len(iB),"crc32":
  crc32,"archive_block_bytes":len(iB)+len(iu),
  "dir_offset":len(iB),"dir_length":ni,"offsets":(len(
  iB),),"header_bytes":iB,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oa=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
ob=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def dL(payload,alphabet_mode,g2,container_mode):
 alphabet=ob if alphabet_mode=="urlsafe"else oa;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 j3=len(chars);k9=(-j3)%4
 if g2=="none"or container_mode=="padding_excluded":
  nk=0
 else:
  nk=k9
 q5=("".join(chars)+"="*nk).encode()
 return q5,j3,nk
def aO(q5,alphabet_mode):
 alphabet=ob if alphabet_mode=="urlsafe"else oa
 try:
  text=q5.decode("ascii")
 except Exception:
  return None
 qk=text.rstrip("=");nk=len(text)-len(qk)
 if nk>2 or"="in qk:
  return None
 if nk and len(text)%4:
  return None
 if len(qk)%4==1:
  return None
 if any(c not in alphabet for c in qk):
  return None
 padded=qk+"="*((-len(qk))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def hT(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,nk=dL(payload,alphabet_mode,
  g2,container_mode)
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"encoded_data_chars":8*j3,
  "padding_chars":8*nk,"encoded_line_crlfs":8*len(eol)*ni,
  "footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=aO(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"base64",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,len(q5),len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("padding_count",nk),(
  "text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"base64_text":text,"base64_data":payload,"base64_encoded":
  q5}
n8=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
n6=("0123456789ABCDEFGHIJKLMNOPQRSTUV");lK={0:0,1:2,2:4,3:5,4:7,5:8}
n7={0:0,2:6,4:4,5:3,7:1}
def dH(payload,alphabet_mode,g2,container_mode):
 alphabet=n6 if alphabet_mode=="hex"else n8;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=lK[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 j3=len(chars);k9=(-j3)%8
 if g2=="none"or container_mode=="padding_excluded":
  nk=0
 else:
  nk=k9
 q5=("".join(chars)+"="*nk).encode()
 return q5,j3,nk
def aK(q5,alphabet_mode):
 alphabet=n6 if alphabet_mode=="hex"else n8
 try:
  text=q5.decode("ascii").upper()
 except Exception:
  return None
 qk=text.rstrip("=");nk=len(text)-len(qk)
 if"="in qk:
  return None
 rem=len(qk)%8
 if rem not in n7:
  return None
 if nk and(len(text)%8 or nk!=n7[rem]):
  return None
 if any(c not in alphabet for c in qk):
  return None
 padded=qk+"="*((-len(qk))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def hP(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,nk=dH(payload,alphabet_mode,
  g2,container_mode)
 if label_mode=="lower_encoded":
  q5=q5.lower()
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"encoded_data_chars":8*j3,
  "padding_chars":8*nk,"encoded_line_crlfs":8*len(eol)*ni,
  "footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=aK(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"base32",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,len(q5),len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("padding_count",nk),(
  "text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"base32_text":text,"base32_data":payload,"base32_encoded":
  q5}
_B16="0123456789ABCDEF";jf="0123456789abcdef"
def dG(payload,alphabet_mode,g2,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  q5="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  q5=" ".join(pairs)
 elif alphabet_mode=="colon":
  q5=":".join(pairs)
 elif alphabet_mode=="0x":
  q5="".join("0x"+p for p in pairs)
 else:
  q5="".join(pairs)
 raw=q5.encode()
 return raw,len(raw),0
def aJ(q5,alphabet_mode):
 try:
  text=q5.decode("ascii")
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
 alphabet=jf if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def hO(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,nk=dG(payload,alphabet_mode,
  g2,container_mode)
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"encoded_data_chars":8*j3,
  "padding_chars":8*nk,"encoded_line_crlfs":8*len(eol)*ni,
  "footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=aJ(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"base16",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,len(q5),len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("padding_count",nk),(
  "text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"base16_text":text,"base16_data":payload,"base16_encoded":
  q5}
def dN(payload,alphabet_mode):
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
def dM(payload,alphabet_mode,g2,container_mode):
 groups=dN(payload,alphabet_mode)
 if alphabet_mode=="space":
  q5=b" ".join(groups)
 else:
  q5=b"".join(groups)
 return q5,len(q5),0
def aP(q5,alphabet_mode):
 try:
  text=q5.decode("ascii")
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
   if dN(raw,"primary")[0].decode()!=group:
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
def hU(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  iC="<~";iv="~>"
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,nk=dM(payload,alphabet_mode,
  g2,container_mode)
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"encoded_data_chars":8*j3,
  "padding_chars":8*nk,"encoded_line_crlfs":8*len(eol)*ni,
  "footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=aP(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"base85",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,len(q5),len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("padding_count",nk),(
  "text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"base85_text":text,"base85_data":payload,"base85_encoded":
  q5}
n9=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
hr=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
hs=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def ce(alphabet_mode):
 if alphabet_mode=="flickr":
  return hr
 if alphabet_mode=="ripple":
  return hs
 return n9
def dJ(payload,alphabet_mode,g2,container_mode):
 alpha=ce(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 i5="".join(reversed(digits));q5=alpha[0]*zeros+i5
 if alphabet_mode=="space":
  groups=[q5[i:i+8]for i in range(0,len(q5),8)];q5=" ".join(groups)
 raw=q5.encode()
 return raw,len(raw)-zeros,zeros
def aM(q5,alphabet_mode):
 try:
  text=q5.decode("ascii")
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
 alpha=ce(alphabet_mode)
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
def hR(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,nk=dJ(payload,alphabet_mode,
  g2,container_mode)
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"encoded_data_chars":8*j3,
  "padding_chars":8*nk,"encoded_line_crlfs":8*len(eol)*ni,
  "footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=aM(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"base58",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,len(q5),len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("padding_count",nk),(
  "text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"base58_text":text,"base58_data":payload,"base58_encoded":
  q5}
fF=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
ji=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
jh=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cf(alphabet_mode):
 if alphabet_mode=="upper":
  return ji
 if alphabet_mode=="lower":
  return jh
 return fF
def dK(payload,alphabet_mode,g2,container_mode):
 alpha=cf(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 i5="".join(reversed(digits));q5=alpha[0]*zeros+i5
 if alphabet_mode=="space":
  groups=[q5[i:i+8]for i in range(0,len(q5),8)];q5=" ".join(groups)
 raw=q5.encode()
 return raw,len(raw)-zeros,zeros
def aN(q5,alphabet_mode):
 try:
  text=q5.decode("ascii")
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
 alpha=cf(alphabet_mode)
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
def hS(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,nk=dK(payload,alphabet_mode,
  g2,container_mode)
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"encoded_data_chars":8*j3,
  "padding_chars":8*nk,"encoded_line_crlfs":8*len(eol)*ni,
  "footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=aN(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"base62",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,len(q5),len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("padding_count",nk),(
  "text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"base62_text":text,"base62_data":payload,"base62_encoded":
  q5}
jg=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def dI(payload,alphabet_mode,g2,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jg[d]for d in digits);i+=2
 kr=len(chars);hd=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jg[d]for d in digits);hd=2
 q5="".join(chars)
 if alphabet_mode=="space":
  groups=[q5[j:j+8]for j in range(0,len(q5),8)];q5=" ".join(groups)
  if groups:
   kr+=len(groups)-1
 raw=q5.encode()
 return raw,kr,hd
def aL(q5,alphabet_mode):
 try:
  text=q5.decode("ascii")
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
 if any(c not in jg for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jg.index(c)for c in text];raw=bytearray()
 o7=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,o7,3):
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
def hQ(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,nk=dI(payload,alphabet_mode,
  g2,container_mode)
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"full_pair_chars":8*j3,
  "final_single_byte_chars":8*nk,"encoded_line_crlfs":8*len(eol)*
  ni,"footer":0 if pJ else 8*len(iv),"footer_crlf":
  0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=aL(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"base45",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,q5.count(b" "),len(iu),len
  (iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("final_single_byte_chars",
  nk),("space_chars",q5.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"base45_text":text,"space_chars":q5.count(b" "),
  "base45_data":payload,"base45_encoded":q5}
jm=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def hI(payload,alphabet_mode,g2,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 nk=(-len(data))%4;padded=data+bytes(nk);chars=[]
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
  chars.extend(jm[d]for d in digits)
 q5="".join(chars)
 if alphabet_mode=="space":
  groups=[q5[j:j+8]for j in range(0,len(q5),8)];q5=" ".join(groups)
 raw=q5.encode()
 return raw,len(raw),nk
def bl(q5,alphabet_mode):
 try:
  text=q5.decode("ascii")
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
 if any(c not in jm for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[jm.index(c)for c in text];raw=bytearray()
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
def qB(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,nk=hI(payload,alphabet_mode,
  g2,container_mode)
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"encoded_chars":8*j3,
  "encoded_line_crlfs":8*len(eol)*ni,"footer":0 if pJ else 8
  *len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=bl(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)<kc:
   ok=False
  if any(g3[kc:]):
   ok=False
  g3=g3[:kc]
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"z85",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,q5.count(b" "),len(iu),len
  (iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("zero_pad_bytes",nk),
  ("space_chars",q5.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"z85_text":text,"space_chars":q5.count(b" "),
  "z85_data":payload,"z85_encoded":q5}
ey=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def eB(mode):
 if mode=="rev_alpha":
  return ey[::-1]
 return ey
def bq(data,mode):
 alpha=eB(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def dO(payload,alphabet_mode,g2,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 q5,stats=bq(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[q5[j:j+8]for j in range(0,len(q5),8)];q5=" ".join(groups)
 raw=q5.encode()
 return raw,len(raw),stats
def aQ(q5,alphabet_mode):
 try:
  text=q5.decode("ascii")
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
 alpha=eB(alphabet_mode)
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
 back=bytes(raw);again,_stats=bq(back,alphabet_mode)
 if again!=text:
  return None
 return back
def hV(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats=dO(payload,alphabet_mode,
  g2,container_mode)
 (qO,qP,pair_count,final_n,final_b,nk)=stats
 if line_size:
  lines=[q5[i:i+line_size]for i in range(0,len(q5),line_size)]
 else:
  lines=[q5]if q5 else[]
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=b"".join(line+eol for line in lines)
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"encoded_chars":8*j3,
  "encoded_line_crlfs":8*len(eol)*ni,"footer":0 if pJ else 8
  *len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  if not eol:
   gF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=ni:
    ok=False
   gF=b"".join(rows)
  if gF!=q5:
   ok=False
  g3=aQ(gF,alphabet_mode)
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"base91",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),len(q5),nk,byte_pad,
  len(text),j3,ni,q5.count(b" "),len(iu),len
  (iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",len(q5)),("final_flush_chars",
  nk),("space_chars",q5.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",qO),("chunk14_count",qP),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,len(q5),nk,j3)
  ,"trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"base91_text":text,"space_chars":q5.count(b" "),
  "base91_data":payload,"base91_encoded":q5}
def hE(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=hE(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def lQ(data,i,cur,limit,mode):
 b=data[i];ln=hE(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def dX(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=lQ(data,i,len(cur),limit,mode)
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
def jC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dX(data,alphabet_mode,line_size,eol)
def cV(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(mS):
   return None
  oL=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    qT=row[:-1]
   else:
    qT=row
   if qT[-1:]in(b" ",b"\t"):
    return None
   oL.append(qT)
 else:
  oL=[];pos=0
  for j,ln in enumerate(mS):
   qT=body[pos:pos+ln]
   if len(qT)!=ln:
    return None
   pos+=ln
   if j<len(mS)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if qT[-1:]in(b" ",b"\t"):
    return None
   oL.append(qT)
  if pos!=len(body):
   return None
 if[len(c)for c in oL]!=mS:
  return None
 text=b"".join(oL)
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
 back=bytes(out);again,_c,_s,_l=dX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rP(seq,line_size=76,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=jC(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"literal_chars":8*mU,"escaped_triplets"
  :24*mw,"literal_space_tab":8*iI,"escaped_space_tab":24*
  ij,"soft_breaks":8*nk,"soft_break_crlfs":8*len(eol)*
  nk,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ
  else 8*len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=cV(gF,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"qp",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("soft_breaks",nk),(
  "literal_space_tab",iI),("text_bytes",len(text)),(
  "literal_count",mU),("escaped_count",mw),(
  "escaped_space_tab",ij),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"qp_text":text,"space_chars":iI,"qp_data":payload,
  "qp_encoded":q5}
jk=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
oc=set(b"!$&'()*+,;=")
def fT(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jk:
  return True
 if mode=="subdelims"and byte in oc:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def jB(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if fT(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def cU(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=jB(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 nk=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],nk,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cU(data,alphabet_mode,line_size,eol)
def co(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(mS):
   return None
  oL=rows
 else:
  oL=[];pos=0
  for ln in mS:
   qT=body[pos:pos+ln]
   if len(qT)!=ln:
    return None
   pos+=ln;oL.append(qT)
  if pos!=len(body):
   return None
 if[len(c)for c in oL]!=mS:
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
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
  elif fT(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=cU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pV(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=hD(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"literal_chars":8*mU,"percent_triplets"
  :24*mw,"line_crlfs":8*len(eol)*nk,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if pJ else 8*len(iv),
  "footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=co(gF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1)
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"pct",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "space_count",iI),("text_bytes",len(text)),("literal_count",
  mU),("escaped_count",mw),("plus_count",ij),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"pct_text":text,"space_chars":iI,"pct_data":
  payload,"pct_encoded":q5}
def fW(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def fV(data,mode):
 offset=fW(mode)
 return"".join(chr(offset+byte)for byte in data)
def dW(data,mode):
 mapped=fV(data,mode)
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
def cq(data,mode,line_size,eol):
 raw=dW(data,mode);mapped=fV(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);pL=len(mapped)-basic
 ri=raw.count(b"-");gH=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,pL,ri,gH,nk,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def fU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cq(data,alphabet_mode,line_size,eol)
def bP(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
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
 offset=fW(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cq(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nq(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=fU(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"punycode_body_chars":8*(j3-
  iI),"delimiter_hyphens":8*iI,"line_crlfs":8*len(eol)*
  nk,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ
  else 8*len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=bP(gF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"puny",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "delimiter_hyphens",iI),("text_bytes",len(text)),(
  "basic_count",mU),("nonbasic_count",mw),(
  "first_hyphen_pos",ij),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"puny_text":text,"hyphen_chars":iI,"puny_data":
  payload,"puny_encoded":q5}
def f7(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def f6(data,mode):
 offset=f7(mode)
 return"".join(chr(offset+byte)for byte in data)
qG=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def f3(ch,mode):
 if mode=="optional":
  return ch in qG
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def f5(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in qG:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in qG and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def d5(data,mode):
 mapped=f6(data,mode)
 if mode=="optional":
  return f5(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def jG(raw,mode):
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
def cy(data,mode,line_size,eol):
 raw=d5(data,mode);mapped=f6(data,mode)
 direct=sum(1 for ch in mapped if f3(ch,mode));r5=len(mapped)-direct
 starts,terms=jG(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,r5,len(starts),starts[0]if starts else-1,nk,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def f4(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cy(data,alphabet_mode,line_size,eol)
def bV(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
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
 offset=f7(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cy(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nS(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=f4(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"utf7_body_chars":8*(j3-iI-
  lv),"shift_starts":8*iI,"shift_terminators":8*
  lv,"line_crlfs":8*len(eol)*nk,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pJ else 8*len(iv),
  "footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=bV(gF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"utf7",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "shift_starts",iI),("text_bytes",len(text)),("direct_count",
  mU),("shifted_count",mw),("first_shift_pos",ij),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",lv),("shift_start_positions",nG),(
  "shift_terminator_positions",qp))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"utf7_text":text,"shift_chars":iI,"utf7_data":
  payload,"utf7_encoded":q5}
def f2(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def f1(byte,mode):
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
def d4(data,mode):
 return"".join(f1(byte,mode)for byte in data).encode("ascii")
def jF(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;mI=0;i=0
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
    mI+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 lW=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-lW-u_count-mI
 return(lW,u_count,esc,first,mI,tuple(dist),other)
def cx(data,mode,line_size,eol):
 raw=d4(data,mode)
 (lW,u_count,esc,first,mI,dist,other)=jF(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(lW,u_count,esc,first,nk,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mI,
  dist,other)
 return body,encoded_chars,stats,lines
def f0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cx(data,alphabet_mode,line_size,eol)
def bU(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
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
 back=bytes(out);again,_c,_s,_l=cx(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nQ(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=f0(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"backslash_chars":8*mU,"u_chars":8*
  mw,"hex_digit_chars":8*lv,"other_body_chars":8*qp,
  "line_crlfs":8*len(eol)*nk,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=bU(gF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"uesc",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("backslash_count"
  ,mU),("u_count",mw),("first_escape_pos",ij),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lv),("hex_digit_distribution",nG),(
  "other_body_chars",qp))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"uesc_text":text,"escape_chars":iI,"uesc_data":
  payload,"uesc_encoded":q5}
def fN(byte,mode):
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
def dT(data,mode):
 return"".join(fN(byte,mode)for byte in data).encode("ascii")
def eH(mode):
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
def ju(raw,mode):
 dist=[0]*16;ent=0;first= -1;mI=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=eH(mode);i=0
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
     mI+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-mI-semi
 return(amp,hash_count,ent,first,mI,tuple(dist),other,x_count,semi
  )
def cm(data,mode,line_size,eol):
 raw=dT(data,mode)
 (amp,hash_count,ent,first,mI,dist,other,x_count,semi)=ju(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,nk,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mI,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def fM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cm(data,alphabet_mode,line_size,eol)
def bN(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eH(mode)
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
 back=bytes(out);again,_c,_s,_l=cm(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mH(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=fM(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,x_count,
  lj)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"ampersand_chars":8*mU,"hash_chars":8*
  mw,"x_chars":8*x_count,"hex_digit_chars":8*lv,
  "semicolon_chars":8*lj,"other_body_chars":8*qp,
  "line_crlfs":8*len(eol)*nk,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=bN(gF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"hent",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "entity_count",iI),("text_bytes",len(text)),("ampersand_count"
  ,mU),("hash_count",mw),("first_entity_pos",ij),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lv),("hex_digit_distribution",nG),(
  "other_body_chars",qp),("x_count",x_count),("semicolon_count",
  lj),("body_chars",j3))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"hent_text":text,"entity_chars":iI,"hent_data":
  payload,"hent_encoded":q5}
def hy(byte,mode):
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
def eC(data,mode):
 return"".join(hy(byte,mode)for byte in data).encode("ascii")
def fL(mode):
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
def lM(raw,mode):
 dist=[0]*16;ent=0;first= -1;mI=0;lW=0;rn=0;space=0
 pat=fL(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);lW+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));rn+=lead
   for c in digits:
    mI+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-lW-mI-space
 return(lW,rn,ent,first,mI,tuple(dist),other,space,
  mI-rn)
def cL(data,mode,line_size,eol):
 raw=eC(data,mode)
 (lW,rn,ent,first,mI,dist,other,space,p7)=lM(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(lW,rn,ent,first,nk,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mI,
  dist,other,space,p7)
 return body,encoded_chars,stats,lines
def hx(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cL(data,alphabet_mode,line_size,eol)
def cj(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fL(mode)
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
 back=bytes(out);again,_c,_s,_l=cL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oP(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=hx(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,x_count,
  lj)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"backslash_chars":8*mU,
  "leading_zero_hex_digit_chars":8*mw,"other_hex_digit_chars":8*
  lj,"space_chars":8*x_count,"other_body_chars":8*qp,
  "line_crlfs":8*len(eol)*nk,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=cj(gF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"css",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("backslash_count"
  ,mU),("leading_zero_hex_digit_count",mw),(
  "first_escape_pos",ij),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lv),(
  "hex_digit_distribution",nG),("other_body_chars",qp),(
  "space_count",x_count),("other_hex_digit_count",lj),(
  "body_chars",j3))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"css_text":text,"escape_chars":iI,"css_data":
  payload,"css_encoded":q5}
def jy(byte,mode):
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
def fQ(data,mode):
 return"".join(jy(byte,mode)for byte in data).encode("ascii")
def hB(mode):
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
def os(raw,mode):
 dist=[0]*16;ent=0;first= -1;mI=0;lW=0;u_count=0;brace=0;mA=0
 pat=hB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);lW+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mA+=1
   for c in digits:
    mI+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-lW-u_count-brace-mI
 return(lW,u_count,ent,first,mI,tuple(dist),other,brace,
  mA)
def dU(data,mode,line_size,eol):
 raw=fQ(data,mode)
 (lW,u_count,ent,first,mI,dist,other,brace,mA)=os(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(lW,u_count,ent,first,nk,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mI,
  dist,other,brace,mA)
 return body,encoded_chars,stats,lines
def jx(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dU(data,alphabet_mode,line_size,eol)
def cS(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hB(mode)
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
 back=bytes(out);again,_c,_s,_l=dU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rl(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=jx(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,x_count,
  lj)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"backslash_chars":8*mU,"u_chars":8*
  mw,"brace_chars":8*x_count,"hex_digit_chars":8*lv,
  "other_body_chars":8*qp,"line_crlfs":8*len(eol)*nk,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ else 8*
  len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=cS(gF,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"js",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("backslash_count"
  ,mU),("u_count",mw),("first_escape_pos",ij),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lv),("hex_digit_distribution",nG),(
  "other_body_chars",qp),("brace_count",x_count),(
  "first_hex_digit_one_count",lj),("body_chars",j3))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"js_text":text,"escape_chars":iI,"js_data":payload
  ,"js_encoded":q5}
def eO(byte,mode):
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
def c5(data,mode):
 return"".join(eO(byte,mode)for byte in data).encode("ascii")
def dZ(mode):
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
def hF(raw,mode):
 dist=[0]*16;ent=0;first= -1;mI=0;lW=0;x_count=0;brace=0;mA=0
 pat=dZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);lW+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mA+=1
   for c in digits:
    mI+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-lW-x_count-brace-mI
 return(lW,x_count,ent,first,mI,tuple(dist),other,brace,
  mA)
def bR(data,mode,line_size,eol):
 raw=c5(data,mode)
 (lW,x_count,ent,first,mI,dist,other,brace,mA)=hF(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(lW,x_count,ent,first,nk,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mI,
  dist,other,brace,mA)
 return body,encoded_chars,stats,lines
def eN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bR(data,alphabet_mode,line_size,eol)
def bB(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dZ(mode)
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
 back=bytes(out);again,_c,_s,_l=bR(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def le(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=eN(payload,alphabet_mode,
  line_size,eol)
 (mU,mw,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,x_count,
  lj)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"backslash_chars":8*mU,"x_chars":8*
  mw,"brace_chars":8*x_count,"hex_digit_chars":8*lv,
  "other_body_chars":8*qp,"line_crlfs":8*len(eol)*nk,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ else 8*
  len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=bB(gF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"regex",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("backslash_count"
  ,mU),("x_count",mw),("first_escape_pos",ij),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lv),("hex_digit_distribution",nG),(
  "other_body_chars",qp),("brace_count",x_count),(
  "first_hex_digit_one_count",lj),("body_chars",j3))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"regex_text":text,"escape_chars":iI,"regex_data":
  payload,"regex_encoded":q5}
dC={}
def qE(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def fE(packed_bytes,n,coder="lzma2",ng="identifiers",bcj
 =False,il=False,files=1,folders=None,e8=None,
 gI=None):
 if folders is None:
  folders=1;e8=[packed_bytes];gI=[n]
 pack=(1+qE(0)+qE(folders)+1+sum(qE(x)for x in
  e8)+1+1+4*folders+1)
 if coder=="lzma1":
  gs=1+3+qE(5)+5
 elif coder=="copy":
  gs=1+1
 else:
  gs=1+1+qE(1)+1
 if bcj:
  gs+=1+4
 unpack=(1+1+qE(folders)+1+folders*(qE(2 if bcj else 1)+
  gs)+1+sum(qE(x)for x in gI)+(qE(n)if bcj
  else 0)+1+1+4*folders+1)
 if ng=="none":
  name_prop=0;name_bytes=0
 elif ng=="x":
  name_bytes=4;name_prop=1+qE(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+qE(1+24*files)+1+24*files
 kj=(1+qE(files)+name_prop+(32 if il else 0)+1)
 total=1+1+pack+unpack+1+kj+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":kj,
  "name_bytes":name_bytes,"name_prop":name_prop}
def i2(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,i9=False,p4=4,coder="lzma2",
 container_mode="primary",ng="identifiers",solid=None,bcj=False,
 il=False):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 wlit=max(1,l4(v))if v else 0
 mo=chunk_size if coder=="lzma2"else max(1,n)
 jV=[seq[i:i+mo]for i in range(0,n,mo)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;cF=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;dm=0;g1=0
 packed_bits=0;j2=0;decoded=[];ok=True;e8=[]
 for ci,chunk in enumerate(jV):
  base=ci*mo;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;iA=0;counts["uncompressed_chunk"]+=1
   j2+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    j2))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;g1+=pad;packed_bits+=payload+pad
   e8.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,iA,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=jA(chunk,i,window,max_len,overlap,i9)
   gD=ell<min_match
   if lazy and not gD and i+1<m:
    oZ,_dn=jA(chunk,i+1,window,max_len,overlap,i9)
    if oZ>=ell+1:
     gD=True
   if gD:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if p4>0 else[];tokens=[];lw=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pm=l4(ell)
    if p4>0 and arg in ring:
     slot=ring.index(arg);charge=4+pm;tkind="rep_match"
    else:
     slot= -1;charge=20+pm;tkind="explicit_match"
    if p4>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[p4:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lw+=charge
  if coder=="lzma1":
   choice="lzma";iA=0;payload=lw+32;pad=(-payload)%8;r1=0
   reset="lzma1"
  else:
   gT=lw+32;pz=(-gT)%8;ew=m*wlit
   lz=(-ew)%8
   if 48+gT+pz<=24+ew+lz:
    choice="lzma"
   else:
    choice="uncompressed"
   r1=(24+ew+lz-(48+gT+pz))
   if choice=="lzma":
    iA=48;payload=gT;pad=pz;reset="dict+state+props"
   else:
    iA=24;payload=ew;pad=lz;reset="uncompressed"
    r1= -r1
  chunk_headers+=iA;g1+=pad;packed_bits+=iA+payload+pad
  e8.append((iA+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iA,payload,pad,r1))
  if choice=="lzma":
   cF+=lw;dm+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    j2+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,j2))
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
   uncomp_bits+=payload;j2+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    j2))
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
 if solid=="nonsolid"and len(jV)>1:
  end_control=8*len(jV)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=fE(packed_bytes,n,coder=coder,ng=ng,bcj=
   bcj,il=il,files=files,folders=len(jV)or 1,
   e8=e8 or[0],gI=[len(c)for c in
   jV]or[0])
 else:
  meta=fE(packed_bytes,n,coder=coder,ng=ng,bcj=
   bcj,il=il,files=files)
 signature=256;fh=8*meta["bytes"]
 if container_mode=="encoded_header":
  rf=meta["bytes"];fb=24+8*rf+8
  enc=fE(fb//8,rf);mr=1+enc["pack"]+enc["unpack"]+1
  fh=8*mr+fb
  meta=dict(meta,bytes=mr,encoded_header_packed=fb)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fh=0
 elif container_mode=="no_container":
  signature=0;fh=0
 fx=cF+uncomp_bits
 split={"signature":signature,"metadata":fh,"chunk_headers":
  chunk_headers,"tokens":fx,"end_marker":dm,
  "padding":g1,"end_control":end_control}
 total=sum(split.values());payload=fx+dm;header=total-payload
 fixed=total-fx
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(jV),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dC={}
def eQ(byte,mode):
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
def c6(data,mode):
 return"".join(eQ(byte,mode)for byte in data).encode("ascii")
def d0(mode):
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
def hG(raw,mode):
 dist=[0]*16;ent=0;first= -1;mI=0;dollar=0;quote=0;lW=0;u_count=0
 zero=0;one=0;pat=d0(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);lW+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    mI+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-lW-u_count-zero-one-mI
 return(dollar,quote,lW,u_count,zero,one,ent,first,mI,tuple
  (dist),other)
def bS(data,mode,line_size,eol):
 raw=c6(data,mode)
 (dollar,quote,lW,u_count,zero,one,ent,first,mI,dist,other)\
  =hG(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,lW,u_count,zero,one,ent,first,nk,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,mI,dist,other)
 return body,encoded_chars,stats,lines
def eP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bS(data,alphabet_mode,line_size,eol)
def bC(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d0(mode)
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
 back=bytes(out);again,_c,_s,_l=bS(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lm(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=eP(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,mU,u_count,zero_count,one_count,
  iI,ij,nk,jr,max_line_len,mean_line_len
  ,lv,nG,qp)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*mU,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  lv,"other_body_chars":8*qp,"line_crlfs":8*len(eol)*
  nk,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ
  else 8*len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=bC(gF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"shell",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",mU)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",ij),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lv),(
  "hex_digit_distribution",nG),("other_body_chars",qp),(
  "body_chars",j3))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"shell_text":text,"escape_chars":iI,"shell_data":
  payload,"shell_encoded":q5}
fH=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def eL(byte,mode):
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
def cT(data,mode):
 return"".join(eL(byte,mode)for byte in data).encode("ascii")
def dV(mode):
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
def hC(raw,mode):
 k7=mode in fH;dist=[0]*(8 if k7 else 16);ent=0;first= -1
 dollar=0;quote=0;lW=0;u_count=0;x_count=0;iN=0;mI=0
 pat=dV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);lW+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if k7:
    iN+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mI+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-lW-u_count-x_count-iN-mI
 return(dollar,quote,lW,u_count,x_count,iN,ent,first,
  mI,tuple(dist),other)
def bO(data,mode,line_size,eol):
 raw=cT(data,mode)
 (dollar,quote,lW,u_count,x_count,iN,ent,first,mI,
  dist,other)=hC(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eL(byte,mode).encode("ascii")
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
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,lW,u_count,x_count,iN,ent,first,
  nk,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,mI,dist,other)
 return body,encoded_chars,stats,lines
def eK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bO(data,alphabet_mode,line_size,eol)
def bw(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dV(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in fH:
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
 back=bytes(out);again,_c,_s,_l=bO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def k6(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=eK(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,mU,u_count,x_count,octal_digit_count,
  iI,ij,nk,jr,max_line_len,mean_line_len
  ,lv,nG,qp)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*mU,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lv,"other_body_chars":8*qp,"line_crlfs":8*len(eol)*
  nk,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ
  else 8*len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=bw(gF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"octal",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",mU)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ij),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lv),("digit_distribution",nG),("other_body_chars",
  qp),("body_chars",j3))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"octal_text":text,"escape_chars":iI,"octal_data":
  payload,"octal_encoded":q5}
cd=("octalesc",)
def hA(byte,mode):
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
def eI(data,mode):
 return"".join(hA(byte,mode)for byte in data).encode("ascii")
def fO(mode):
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
def lO(raw,mode):
 k7=mode in cd;dist=[0]*(8 if k7 else 16);ent=0
 first= -1;dollar=0;quote=0;lW=0;u_count=0;x_count=0;iN=0;mI=0
 pat=fO(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);lW+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if k7:
    iN+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mI+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-lW-u_count-x_count-iN-mI
 return(dollar,quote,lW,u_count,x_count,iN,ent,first,
  mI,tuple(dist),other)
def cQ(data,mode,line_size,eol):
 raw=eI(data,mode)
 (dollar,quote,lW,u_count,x_count,iN,ent,first,mI,
  dist,other)=lO(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=hA(byte,mode).encode("ascii")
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
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,lW,u_count,x_count,iN,ent,first,
  nk,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,mI,dist,other)
 return body,encoded_chars,stats,lines
def hz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cQ(data,alphabet_mode,line_size,eol)
def cn(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fO(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cd:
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
 back=bytes(out);again,_c,_s,_l=cQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pa(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=hz(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,mU,u_count,x_count,octal_digit_count,
  iI,ij,nk,jr,max_line_len,mean_line_len
  ,lv,nG,qp)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*mU,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lv,"other_body_chars":8*qp,"line_crlfs":8*len(eol)*
  nk,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ
  else 8*len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=cn(gF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"hex",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",mU)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ij),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lv),("digit_distribution",nG),("other_body_chars",
  qp),("body_chars",j3))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"hex_text":text,"escape_chars":iI,"hex_data":
  payload,"hex_encoded":q5}
ez=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
ba=("octalesc",)
def dR(byte,mode):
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
def cg(data,mode):
 return"".join(dR(byte,mode)for byte in data).encode("ascii")
def cJ(mode):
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
def dP(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def fJ(raw,mode):
 hZ=mode in ez;k7=mode in ba
 if hZ:
  dist=[0]*2
 elif k7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;lW=0;zero_count=0;x_count=0
 iN=0;mI=0;gl=0;pat=cJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dP(m,mode);b_count+=token.count(98)
   lW+=token.count(92);x_count+=token.count(120)
   if hZ:
    gl+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif k7:
    iN+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mI+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-lW-zero_count-x_count-iN\
  -mI
 return(b_count,one_count,lW,zero_count,x_count,iN,ent,
  first,mI,tuple(dist),other,gl)
def br(data,mode,line_size,eol):
 raw=cg(data,mode)
 (b_count,one_count,lW,zero_count,x_count,iN,ent,first,
  mI,dist,other,gl)=fJ(raw,mode)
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
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,lW,zero_count,x_count,iN,ent,
  first,nk,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,mI,dist,other,gl)
 return body,encoded_chars,stats,lines
def dQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return br(data,alphabet_mode,line_size,eol)
def bb(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cJ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dP(m,mode)
   if mode in ez:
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
 back=bytes(out);again,_c,_s,_l=br(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hY(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=dQ(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,mU,zero_count,x_count,octal_digit_count,
  iI,ij,nk,jr,max_line_len,mean_line_len
  ,lv,nG,qp,binary_digit_count)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*mU,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*lv,"other_body_chars":8*qp,
  "line_crlfs":8*len(eol)*nk,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pJ else 8*len(iv),"footer_crlf":0 if
  pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=bb(gF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"binary",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",mU),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",ij),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lv),(
  "digit_distribution",nG),("other_body_chars",qp),(
  "body_chars",j3),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"binary_text":text,"escape_chars":iI,"binary_data"
  :payload,"binary_encoded":q5}
dy=("primary","boundary","check","minimal","chrprint")
aY=("primary","boundary","check","minimal","chrprint",
 "dent")
aT=("binesc",);aZ=("octalesc",)
def cO(byte,mode):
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
def bI(data,mode):
 return"".join(cO(byte,mode)for byte in data).encode("ascii"
  )
def ck(mode):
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
def cM(m,mode):
 return m.group(1)
def eD(raw,mode):
 gz=mode in aY;hZ=mode in aT
 k7=mode in aZ
 if gz:
  dist=[0]*10
 elif hZ:
  dist=[0]*2
 elif k7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;lW=0;binary_digit_count=0
 x_count=0;iN=0;mI=0;pat=ck(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cM(m,mode);d_count+=token.count(100)
   lW+=token.count(92);x_count+=token.count(120)
   if gz:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hZ:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif k7:
    iN+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mI+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-lW-binary_digit_count-x_count\
  -iN-mI
 total_digit_count=decimal_digit_count+binary_digit_count+iN+mI
 return(d_count,decimal_digit_count,lW,binary_digit_count,x_count,
  iN,ent,first,mI,tuple(dist),other,total_digit_count)
def bc(data,mode,line_size,eol):
 raw=bI(data,mode)
 (d_count,decimal_digit_count,lW,binary_digit_count,x_count,
  iN,ent,first,mI,dist,other,total_digit_count)=eD(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cO(byte,mode).encode("ascii")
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
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,lW,binary_digit_count,x_count,
  iN,ent,first,nk,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,mI,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def cN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bc(data,alphabet_mode,line_size,eol)
def a4(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ck(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cM(m,mode)
   if mode in dy:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aT:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aZ:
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
def gy(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=cN(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,mU,binary_digit_count,x_count,
  octal_digit_count,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,
  total_digit_count)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*mU,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lv,"other_body_chars":8*
  qp,"line_crlfs":8*len(eol)*nk,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pJ else 8*len(iv),
  "footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=a4(gF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"decimal",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  mU),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ij),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lv),("digit_distribution",
  nG),("other_body_chars",qp),("body_chars",j3),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"decimal_text":text,"escape_chars":iI,
  "decimal_data":payload,"decimal_encoded":q5}
dF=("primary","boundary","check","minimal","chrprint")
a2=("primary","boundary","check","minimal","chrprint")
aI=("descesc","dent");aV=("binesc",)
a3=("octalesc",)
def c7(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cv(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def c9(byte,mode):
 if mode=="minimal":
  return"\\t"+cv(byte)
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
  return"\\t"+c7(byte)
 return"\\t"+c7(byte)
def bT(data,mode):
 return"".join(c9(byte,mode)for byte in data).encode("ascii"
  )
def cw(mode):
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
def bD(m,mode):
 return m.group(1)
def eS(raw,mode):
 hk=mode in a2
 gz=mode in aI
 hZ=mode in aV;k7=mode in a3
 if hk:
  dist=[0]*3
 elif gz:
  dist=[0]*10
 elif hZ:
  dist=[0]*2
 elif k7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;lW=0;decimal_digit_count=0
 x_count=0;iN=0;mI=0;pat=cw(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bD(m,mode)
   t_count+=token.count(116);lW+=token.count(92);x_count+=token.count(120)
   if hk:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gz:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hZ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif k7:
    iN+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mI+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-lW-decimal_digit_count\
  -x_count-iN-mI
 total_digit_count=ternary_digit_count+decimal_digit_count+iN+mI
 return(t_count,ternary_digit_count,lW,decimal_digit_count,x_count
  ,iN,ent,first,mI,tuple(dist),other,total_digit_count)
def bk(data,mode,line_size,eol):
 raw=bT(data,mode)
 (t_count,ternary_digit_count,lW,decimal_digit_count,x_count,
  iN,ent,first,mI,dist,other,total_digit_count)=eS(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=c9(byte,mode).encode("ascii")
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
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,lW,decimal_digit_count,x_count
  ,iN,ent,first,nk,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,mI,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def c8(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bk(data,alphabet_mode,line_size,eol)
def a8(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cw(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bD(m,mode)
   if mode in dF:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aV:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a3:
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
 back=bytes(out);again,_c,_s,_l=bk(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hj(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=c8(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,mU,decimal_digit_count,x_count,
  octal_digit_count,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,
  total_digit_count)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*mU,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lv,"other_body_chars":8*
  qp,"line_crlfs":8*len(eol)*nk,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pJ else 8*len(iv),
  "footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=a8(gF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"ternary",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  mU),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ij),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lv),("digit_distribution",
  nG),("other_body_chars",qp),("body_chars",j3),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"ternary_text":text,"escape_chars":iI,
  "ternary_data":payload,"ternary_encoded":q5}
bH=("primary","boundary","check","minimal","chrprint")
aA=("primary","boundary","check","minimal",
 "chrprint")
am=("ternesc",);al=("descesc","dent")
au=("binesc",);aB=("octalesc",)
def bx(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bg(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def ah(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bz(byte,mode):
 if mode=="minimal":
  return"\\q"+bg(byte)
 if mode=="ternesc":
  return"\\t"+ah(byte)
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
  return"\\q"+bx(byte)
 return"\\q"+bx(byte)
def a6(data,mode):
 return"".join(bz(byte,mode)for byte in data).encode(
  "ascii")
def bh(mode):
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
def aX(m,mode):
 return m.group(1)
def cr(raw,mode):
 dt=mode in aA
 hk=mode in am
 gz=mode in al
 hZ=mode in au
 k7=mode in aB
 if dt:
  dist=[0]*4
 elif hk:
  dist=[0]*3
 elif gz:
  dist=[0]*10
 elif hZ:
  dist=[0]*2
 elif k7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;lW=0;ternary_digit_count=0
 x_count=0;iN=0;mI=0;pat=bh(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=aX(m,mode)
   q_count+=token.count(113);lW+=token.count(92);x_count+=token.count(120)
   if dt:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hk:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gz:
    for c in digits:
     dist[c-48]+=1
   elif hZ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif k7:
    iN+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mI+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-lW-ternary_digit_count\
  -x_count-iN-mI
 total_digit_count=quaternary_digit_count+ternary_digit_count+iN\
  +mI
 return(q_count,quaternary_digit_count,lW,ternary_digit_count,
  x_count,iN,ent,first,mI,tuple(dist),other,
  total_digit_count)
def aS(data,mode,line_size,eol):
 raw=a6(data,mode)
 (q_count,quaternary_digit_count,lW,ternary_digit_count,x_count,
  iN,ent,first,mI,dist,other,total_digit_count)=cr(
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
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,lW,ternary_digit_count,
  x_count,iN,ent,first,nk,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mI,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def by(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aS(data,alphabet_mode,line_size,eol)
def aC(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bh(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=aX(m,mode)
   if mode in bH:
    value=int(digits,4)
   elif mode in am:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in au:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aB:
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
 back=bytes(out);again,_c,_s,_l=aS(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def dr(seq,line_size=64,alphabet_mode="primary",g2
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=by(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,mU,ternary_digit_count,x_count,
  octal_digit_count,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,
  total_digit_count)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*mU,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lv,
  "other_body_chars":8*qp,"line_crlfs":8*len(eol)*nk,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ else 8*
  len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=aC(gF,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"quaternary",data_mode,n,8*len(iB),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  mU),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ij),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lv),("digit_distribution",
  nG),("other_body_chars",qp),("body_chars",j3),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"quaternary_text":text,"escape_chars":iI,
  "quaternary_data":payload,"quaternary_encoded":q5}
dD=("primary","boundary","check","minimal","chrprint")
a0=("primary","boundary","check","minimal","chrprint")
an=("quatesc",);aH=("ternesc",)
aG=("descesc","dent");aU=("binesc",)
a1=("octalesc",)
def cW(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ct(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aD(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cY(byte,mode):
 if mode=="minimal":
  return"\\5"+ct(byte)
 if mode=="quatesc":
  return"\\q"+ai(byte)
 if mode=="ternesc":
  return"\\t"+aD(byte)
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
  return"\\5"+cW(byte)
 return"\\5"+cW(byte)
def bQ(data,mode):
 return"".join(cY(byte,mode)for byte in data).encode("ascii"
  )
def cu(mode):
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
def bA(m,mode):
 return m.group(1)
def eM(raw,mode):
 g7=mode in a0
 dt=mode in an
 hk=mode in aH
 gz=mode in aG
 hZ=mode in aU;k7=mode in a1
 if g7:
  dist=[0]*5
 elif dt:
  dist=[0]*4
 elif hk:
  dist=[0]*3
 elif gz:
  dist=[0]*10
 elif hZ:
  dist=[0]*2
 elif k7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;lW=0
 quaternary_digit_count=0;x_count=0;iN=0;mI=0
 pat=cu(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bA(m,mode)
   if g7:
    five_count+=token.count(53)
   lW+=token.count(92);x_count+=token.count(120)
   if g7:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif dt:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hk:
    for c in digits:
     dist[c-48]+=1
   elif gz:
    for c in digits:
     dist[c-48]+=1
   elif hZ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif k7:
    iN+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mI+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-lW-quaternary_digit_count\
  -x_count-iN-mI
 total_digit_count=senary_digit_count+quaternary_digit_count+iN+mI
 return(five_count,senary_digit_count,lW,quaternary_digit_count,
  x_count,iN,ent,first,mI,tuple(dist),other,
  total_digit_count)
def bj(data,mode,line_size,eol):
 raw=bQ(data,mode)
 (five_count,senary_digit_count,lW,quaternary_digit_count,x_count,
  iN,ent,first,mI,dist,other,total_digit_count)=eM(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cY(byte,mode).encode("ascii")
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
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,lW,quaternary_digit_count,
  x_count,iN,ent,first,nk,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mI,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bj(data,alphabet_mode,line_size,eol)
def a7(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cu(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bA(m,mode)
   if mode in dD:
    value=int(digits,5)
   elif mode in an:
    value=int(digits,4)
   elif mode in aH:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aU:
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
def g6(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=cX(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,mU,quaternary_digit_count,x_count,
  octal_digit_count,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,
  total_digit_count)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*mU,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lv,
  "other_body_chars":8*qp,"line_crlfs":8*len(eol)*nk,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ else 8*
  len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=a7(gF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"quinary",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",mU),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ij),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lv),("digit_distribution",nG),("other_body_chars",
  qp),("body_chars",j3),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"quinary_text":text,"escape_chars":iI,
  "quinary_data":payload,"quinary_encoded":q5}
ca=("primary","boundary","check","minimal","chrprint")
aE=("primary","boundary","check","minimal","chrprint"
 )
ak=("unesc",);ay=("nonesc",)
aj=("octesc",);ae=("septesc",)
az=("senesc",);ar=("quinesc",)
ab=("quatesc",);at=("ternesc",)
aq=("descesc","dent");ax=("binesc",)
aF=("octalesc",)
def bJ(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def bu(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def af(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def ad(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aw(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def ao(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def ap(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bL(byte,mode):
 if mode=="minimal":
  return"\\d"+bu(byte)
 if mode=="unesc":
  return"\\u"+ag(byte)
 if mode=="nonesc":
  return"\\9"+av(byte)
 if mode=="octesc":
  return"\\8"+af(byte)
 if mode=="septesc":
  return"\\7"+ad(byte)
 if mode=="senesc":
  return"\\6"+aw(byte)
 if mode=="quinesc":
  return"\\5"+ao(byte)
 if mode=="quatesc":
  return"\\q"+aa(byte)
 if mode=="ternesc":
  return"\\t"+ap(byte)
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
  return"\\d"+bJ(byte)
 return"\\d"+bJ(byte)
def be(data,mode):
 return"".join(bL(byte,mode)for byte in data).encode(
  "ascii")
def bv(mode):
 if mode=="minimal":
  return re.compile(rb"\\d(0|[1-9AB][0-9AB]{0,2})")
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
 return re.compile(rb"\\d([0-9AB]{3})")
def a5(m,mode):
 return m.group(1)
def cP(raw,mode):
 ef=mode in aE
 fA=mode in ak
 iM=mode in ay
 fj=mode in aj
 er=mode in ae
 iZ=mode in az
 g7=mode in ar
 dt=mode in ab
 hk=mode in at
 gz=mode in aq
 hZ=mode in ax
 k7=mode in aF
 if ef:
  dist=[0]*12
 elif fA:
  dist=[0]*11
 elif iM:
  dist=[0]*9
 elif fj:
  dist=[0]*8
 elif er:
  dist=[0]*7
 elif iZ:
  dist=[0]*6
 elif g7:
  dist=[0]*5
 elif dt:
  dist=[0]*4
 elif hk:
  dist=[0]*3
 elif gz:
  dist=[0]*10
 elif hZ:
  dist=[0]*2
 elif k7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;duodecary_digit_count=0;lW=0;undecary_digit_count=0
 x_count=0;iN=0;mI=0;pat=bv(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a5(m,mode)
   if ef:
    d_count+=token.count(100)
   lW+=token.count(92);x_count+=token.count(120)
   if ef:
    duodecary_digit_count+=len(digits)
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif fA:
    undecary_digit_count+=len(digits)
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif iM:
    for c in digits:
     dist[c-48]+=1
   elif fj:
    for c in digits:
     dist[c-48]+=1
   elif er:
    for c in digits:
     dist[c-48]+=1
   elif iZ:
    for c in digits:
     dist[c-48]+=1
   elif g7:
    for c in digits:
     dist[c-48]+=1
   elif dt:
    for c in digits:
     dist[c-48]+=1
   elif hk:
    for c in digits:
     dist[c-48]+=1
   elif gz:
    for c in digits:
     dist[c-48]+=1
   elif hZ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif k7:
    iN+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mI+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-duodecary_digit_count-lW-undecary_digit_count\
  -x_count-iN-mI
 total_digit_count=duodecary_digit_count+undecary_digit_count+iN\
  +mI
 return(d_count,duodecary_digit_count,lW,undecary_digit_count,
  x_count,iN,ent,first,mI,tuple(dist),other,
  total_digit_count)
def aW(data,mode,line_size,eol):
 raw=be(data,mode)
 (d_count,duodecary_digit_count,lW,undecary_digit_count,x_count,
  iN,ent,first,mI,dist,other,total_digit_count)=cP(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bL(byte,mode).encode("ascii")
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
 nk=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,duodecary_digit_count,lW,undecary_digit_count,
  x_count,iN,ent,first,nk,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mI,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aW(data,alphabet_mode,line_size,eol)
def aR(body,mode,line_size,eol,mS):
 if not body:
  return b""if not mS else None
 oL=[];pos=0
 for idx,ln in enumerate(mS):
  qT=body[pos:pos+ln]
  if len(qT)!=ln:
   return None
  pos+=ln;oL.append(qT)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oL:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oL)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bv(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a5(m,mode)
   if mode in ca:
    value=int(digits,12)
   elif mode in ak:
    value=int(digits,11)
   elif mode in ay:
    value=int(digits,9)
   elif mode in aj:
    value=int(digits,8)
   elif mode in ae:
    value=int(digits,7)
   elif mode in az:
    value=int(digits,6)
   elif mode in ar:
    value=int(digits,5)
   elif mode in ab:
    value=int(digits,4)
   elif mode in at:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in ax:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aF:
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
 back=bytes(out);again,_c,_s,_l=aW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ee(seq,line_size=64,alphabet_mode="primary",g2=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=fY(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,l4(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nJ=(data_bits+7)//8;data_bytes=dict_bytes+nJ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nJ*8-data_bits)).to_bytes(nJ,"big")if nJ else b""
  else:
   sym=bytes(nJ)
  payload=dictionary+sym;byte_pad=nJ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iC=(f"-----begin {member_name}-----")
  iv=(f"-----end {member_name}-----")
 else:
  iC=(f"-----BEGIN {member_name}-----")
  iv=(f"-----END {member_name}-----")
 iB=iC.encode()+eol;iu=iv.encode()+eol
 q5,j3,stats,lines=bK(payload,alphabet_mode,
  line_size,eol)
 (d_count,duodecary_digit_count,mU,undecary_digit_count,x_count,
  octal_digit_count,iI,ij,nk,jr,
  max_line_len,mean_line_len,lv,nG,qp,
  total_digit_count)=stats
 ni=len(lines)
 pJ=container_mode in("no_header_footer","header_footer_excluded")
 kp=b""if pJ else iB
 kq=b""if pJ else iu;body=q5+(eol if lines else b"")
 text=kp+body+kq
 split={"header":0 if pJ else 8*len(iC),"header_crlf":0 if
  pJ else 8*len(eol),"d_chars":8*d_count,"duodecary_digit_chars":8*
  duodecary_digit_count,"backslash_chars":8*mU,
  "undecary_digit_chars":8*undecary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lv,
  "other_body_chars":8*qp,"line_crlfs":8*len(eol)*nk,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pJ else 8*
  len(iv),"footer_crlf":0 if pJ else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 g4=data_bits;iA=total-g4;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pJ:
   if not raw.startswith(iB):
    ok=False
   raw=raw[len(iB):]
   if not raw.endswith(iu):
    ok=False
   raw=raw[:len(raw)-len(iu)]if iu else raw
  gF=raw
  if gF!=body:
   ok=False
  g3=aR(gF,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if g3 is None:
   ok=False;g3=b""
  kc=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(g3)!=kc:
   ok=False
  if alphabet_mode=="check":
   if len(g3)<4:
    ok=False;g3=b""
   else:
    body,chk=(g3[:-4],g3[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    g3=body
  if g3!=payload:
   ok=False
  if len(g3)!=data_bytes:
   ok=False
  fork=g3
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");et=len(sym)*8;decoded=[]
    for t in range(n):
     shift=et-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];j2=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;j2+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,j2))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iA/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iA\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nn=((0,n,"duodecary",data_mode,n,8*len(iB),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iC,member_name,line_size,alphabet_mode,line_size,
  data_bytes,ni,len(iB),j3,nk,byte_pad,len
  (text),j3,ni,iI,len(iu),len(
  iu),len(text),line_size,data_mode,len(iB),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iC.encode()),tuple(iv.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iB)),("data_bytes",data_bytes),("lines",
  ni),("encoded_chars",j3),("line_breaks",nk),(
  "escape_count",iI),("text_bytes",len(text)),("d_count",d_count
  ),("duodecary_digit_count",duodecary_digit_count),("backslash_count",
  mU),("undecary_digit_count",undecary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ij),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lv),("digit_distribution",
  nG),("other_body_chars",qp),("body_chars",j3),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iA,"preamble":iA,
  "payload":g4,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nn,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iA,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nk,"archive_pad_bytes":nk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,j3,nk,j3),
  "trailer_hex":(tuple(iu),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iB),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iB),"main_block":len
  (iB),"file_block":len(iB),"archive_block_bytes":len(
  iB)+len(iu),"dir_offset":len(iB),
  "dir_length":ni,"offsets":(len(iB),),"header_bytes":
  iB,"duodecary_text":text,"escape_chars":iI,
  "duodecary_data":payload,"duodecary_encoded":q5}
def b1(ids):
 key=tuple(ids)
 if key in dC:
  return dC[key]
 result=ac(list(ids));dC[key]=result
 return result
def ac(ids):
 freq=iw(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=cD(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=ee(ids)
 ex=float(ee(ids,alphabet_mode="unesc")["total"])
 gY=float(ee(ids,alphabet_mode="nonesc")["total"])
 el=float(ee(ids,alphabet_mode="octesc")["total"]
  )
 du=float(ee(ids,alphabet_mode="septesc")[
  "total"])
 g9=float(ee(ids,alphabet_mode="senesc")["total"])
 fn=float(g6(ids)["total"])
 cE=float(dr(ids)["total"])
 fw=float(hj(ids)["total"])
 eX=float(gy(ids)["total"])
 gm=float(hY(ids)["total"])
 mJ=float(pa(ids)["total"]);iO=float(k6(ids)["total"])
 i4=float(lm(ids)["total"])
 iS=float(le(ids)["total"]);pg=float(rl(ids)["total"])
 me=float(oP(ids)["total"]);kB=float(mH(ids)["total"])
 ly=float(nQ(ids)["total"]);lC=float(nS(ids)["total"])
 lc=float(nq(ids)["total"]);nm=float(pV(ids)["total"])
 pZ=float(rP(ids)["total"]);gj=float(hV(ids)["total"])
 nY=float(qB(ids)["total"])
 ge=float(hQ(ids)["total"])
 gg=float(hS(ids)["total"])
 gf=float(hR(ids)["total"])
 gi=float(hU(ids)["total"])
 gc=float(hO(ids)["total"])
 gd=float(hP(ids)["total"])
 gh=float(hT(ids)["total"])
 lG=float(nX(ids)["total"]);nW=float(qz(ids)["total"])
 nT=float(qw(ids)["total"]);mL=float(pd(ids)["total"])
 mK=float(pb(ids)["total"]);mF=float(o8(ids)["total"])
 nU=float(qx(ids)["total"]);nl=float(pU(ids)["total"])
 n3=float(qD(ids)["total"]);lU=float(oA(ids)["total"])
 mR=float(po(ids)["total"]);lV=float(oB(ids)["total"])
 l3=float(oH(ids)["total"]);nu=float(p1(ids)["total"])
 oz=float(qL(ids)["total"]);j1=float(md(ids)["total"])
 nM=float(qo(ids)["total"])
 ha=float(i2(ids)["total"])
 n1=float(qC(ids)["total"]);lH=float(n2(ids)["total"])
 kt=float(mG(ids)["total"]);qA=float(sn(ids)["total"])
 h6=float(jO(ids)["total"]);m8=float(pC(ids)["total"])
 d6=float(eT(ids,0.5)[0])if n else 0.0
 iK=float(kQ(ids)["total"])
 kR=float(m6(ids)["total"]);kO=float(m3(ids)["total"])
 m0=float(py(ids)["total"]);kP=float(m4(ids)["total"])
 m5=float(pA(ids)["total"])
 he=float(i7(ids)["total"])
 mZ=float(pv(ids)["total"]);lI=float(n4(ids)["total"])
 go=float(h5(ids)["total"])
 eY=float(gA(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];q3=j6(ids)
 pm_c=rK(ids);gol=iy(ids);rans_c=nt(ids);tans_c=nL(ids)
 mQ,_,_=gL(freq)
 kC=float(sum(f*mQ[x]for x,f in freq.items()))
 ft=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 rm=n*h_bits;_,px=rq(ids);bwt=oG(ids);ppm=pX(ids)
 ctw=oQ(ids);rep=ep(ids);dmc=oW(ids)
 kS=float(m7(ids)["total"])
 g0=[("duodecary",b_lz),("undecary",ex),("nonary",
  gY),("octonary",el),("septenary",du)
  ,("senary",g9),("quinary",fn),("quaternary",
  cE),("ternary",fw),("decimal",eX),(
  "binary",gm),("hex",mJ),("octal",iO),("shell"
  ,i4),("regex",iS),("js",pg),("css",me),(
  "hent",kB),("uesc",ly),("utf7",lC),("puny",
  lc),("pct",nm),("qp",pZ),("base91",gj),(
  "z85",nY),("base45",ge),("base62",gg),(
  "base58",gf),("base85",gi),("base16",gc),
  ("base32",gd),("base64",gh),("yenc",lG),(
  "xxe",nW),("uue",nT),("hqx",mL),("hog",mK),
  ("grp",mF),("wad",nU),("pak",nl),("zoo",n3)
  ,("arc",lU),("lha",mR),("arj",lV),("cab",l3
  ),("rar",nu),("ar",oz),("cpio",j1),("tar",
  nM),("7z",ha),("zip",n1),("zlib",lH),(
  "gzip",kt),("xz",qA),("bzip2",h6),("lzx",
  m8),("lznt1",iK),("lzrw",kR),("lzjb",kO
  ),("lzf",m0),("lzma",kP),("lzo",m5),("snappy",
  he),("lz4",mZ),("zstd",lI),("brotli",
  go),("deflate",eY),("lzss",kS),("lzw",
  float(pB(ids)["total"])),("lz77",kS),("adaptive_huffman",
  float(eU(ids))),("elias_delta",float(q3["totals"][
  "delta"])),("elias_gamma",float(q3["totals"]["gamma"])),(
  "elias_omega",float(q3["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",kC),
  ("shannon_length",ft),("fixed_length",float(n*l4(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",rm),(
  "arithmetic_terminated",rm+2 if n else 0.0),("adaptive_arithmetic"
  ,d6),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",px)]
 h9=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  g0)
 elems=core["elements"];counts=core["counts"];mW=counts.get("literal",0)
 rep_n=0;kd=0;r9=mW;gS=core["archive_blocks"]
 ev=core["extra_n"];qQ=core["chunks"]
 def nI(vals):
  return(r12(rz(vals)),r12(ne(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(rL(vals)))
 def mj(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def jW(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];pq=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 ro=sorted(pq,key=lambda r:(-r[1],repr(r[0])))[:10]
 kK=sorted(pq,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=l4(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 lr=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "d_chars",split["d_chars"]),("duodecary_digit_chars",split[
  "duodecary_digit_chars"]),("backslash_chars",split["backslash_chars"]),
  ("undecary_digit_chars",split["undecary_digit_chars"]),("x_chars",split
  ["x_chars"]),("octal_digit_chars",split["octal_digit_chars"]),(
  "hex_digit_chars",split["hex_digit_chars"]),("other_body_chars",split[
  "other_body_chars"]),("line_crlfs",split["line_crlfs"]),("final_crlf",
  split["final_crlf"]),("footer",split["footer"]),("footer_crlf",split[
  "footer_crlf"]),))
 r1=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];h7=[e[6]for e in elems]
 fm=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-rm),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),r9,mW,rep_n,kd,qQ,
  gS,ev,n,r12(ratio(r9,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kd,r9)),nI(ml_vals),nI(of_vals)
  ,nI(h7),mj(ml_vals),mj(of_vals),mj
  (core["rep_slots"]),mj([e[2]for e in elems]),lr,(core[
  "wlit"],core["chunk_size"],core["window"]),(qQ,gS,
  ev),(r9,qQ,n),tuple(ro),tuple(kK),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  r1,jW((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),jW((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",qQ,qQ),("header_block",gS,qQ),(
  "extra_block",ev,qQ),("token",r9,r9),(
  "literal",mW,r9),("rep_match",rep_n,r9),(
  "explicit_match",kd,r9),("match",rep_n+kd,r9)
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
 ja=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 iQ,prev=[],None
 for k in ks:
  pc=ee(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   qZ=(0.0,)*6
  else:
   qZ=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  iQ.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+qZ);prev=vals
 di=(fm,h9,ja,tuple(iQ
  ))
 primary=per_token
 def jb(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=ee(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def jP(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 hl=[jb("line_76",line_size=76),jb("line_72",
  line_size=72),jb("no_wrapping",line_size=0),jb(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jb
  ("minimal_duodecary",alphabet_mode="minimal"),jb(
  "undecary_escape",alphabet_mode="unesc"),jb("nonary_escape",
  alphabet_mode="nonesc"),jb("octonary_escape",alphabet_mode=
  "octesc"),jb("septenary_escape",alphabet_mode="septesc"),
  jb("senary_escape",alphabet_mode="senesc"),jb(
  "quinary_escape",alphabet_mode="quinesc"),jb(
  "quaternary_escape",alphabet_mode="quatesc"),jb(
  "ternary_escape",alphabet_mode="ternesc"),jb("decimal_escape",
  alphabet_mode="descesc"),jb("decimal_entity",alphabet_mode=
  "dent"),jb("binary_escape",alphabet_mode="binesc"),jb
  ("hex_escape",alphabet_mode="hexesc"),jb("octal_escape",
  alphabet_mode="octalesc"),jb("shell_escape",alphabet_mode=
  "shellesc"),jb("regex_escape",alphabet_mode="regexesc"),
  jb("js_escape",alphabet_mode="jsesc"),jb("css_escape"
  ,alphabet_mode="cssesc"),jb("html_entity",alphabet_mode="hent"
  ),jb("chr_printable",alphabet_mode="chrprint"),jb(
  "checksum_double_sha256",alphabet_mode="check"),jb("lf",
  line_mode="lf"),jb("longer_label",label_mode="longer"),
  jb("no_header_footer",container_mode="no_header_footer"),
  jb("header_footer_excluded",container_mode=
  "header_footer_excluded"),jb("crlfs_excluded",container_mode=
  "crlfs_excluded"),jb("container_excluded",container_mode=
  "data_only"),jb("data_8bit",data_mode="byte8"),jb(
  "data_utf8_newline",data_mode="utf8"),jb("data_dictionary",
  data_mode="dictionary"),jb("reversed",list(reversed(ids))),
  jb("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jb("hapax_removed",[x for x in ids if x not in hapax]),
  jb("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  hl.append(jb(f"cap_{cap_k}_overflow",jP(
   cap_k)))
 half=n//2
 rG=[jb("first_half",ids[:half]),jb("second_half",
  ids[half:]),jb("even_positions",ids[1::2]),jb(
  "odd_positions",ids[0::2])]
 if hapax:
  mn=fY(hapax)[0];oX=[x for x in ids if x!=mn]
 else:
  oX=list(ids)
 q1=[]
 for x in ids:
  q1.append(x)
  if x in hapax:
   q1.append(x)
 i0=[jb("drop_one_hapax_type",oX),jb(
  "duplicate_hapax",q1)]
 variants=(tuple(hl),tuple(rG),tuple(i0))
 sgt=r4(freq)if n else{"h":0.0,"p0":0.0}
 qh=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=li(freq)[0];katz_h=gM(freq)[0];jm_h=j9(jm_qs(freqs))
 kn_h,mkn_h,_=kH(freq);wb_h,nV,_=lE(freq)
 q7,p9,sd_b=dd(ids);huff_l=ratio(kC,n)
 nD=ratio(ft,n);ra=float(l4(v))if v>1 else 0.0
 hJ=(eT(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(px,n)
 lz_c=len(kN(ids)["phrases"]);rt=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 rM=ratio(sum(ppm["escape_counts"].values()),n)
 q7=[("duodecary",ratio(b_lz,n)*ln2),("undecary",ratio(
  ex,n)*ln2),("nonary",ratio(gY,n)*ln2),("octonary"
  ,ratio(el,n)*ln2),("septenary",ratio(du,n)*ln2
  ),("senary",ratio(g9,n)*ln2),("quinary",ratio(fn,n
  )*ln2),("quaternary",ratio(cE,n)*ln2),("ternary",ratio(
  fw,n)*ln2),("decimal",ratio(eX,n)*ln2),("binary",
  ratio(gm,n)*ln2),("hex",ratio(mJ,n)*ln2),("octal",
  ratio(iO,n)*ln2),("shell",ratio(i4,n)*ln2),("regex",
  ratio(iS,n)*ln2),("js",ratio(pg,n)*ln2),("css",ratio(
  me,n)*ln2),("hent",ratio(kB,n)*ln2),("uesc",ratio(
  ly,n)*ln2),("utf7",ratio(lC,n)*ln2),("puny",ratio(
  lc,n)*ln2),("pct",ratio(nm,n)*ln2),("qp",ratio(pZ,
  n)*ln2),("base91",ratio(gj,n)*ln2),("z85",ratio(nY,n)*
  ln2),("base45",ratio(ge,n)*ln2),("base62",ratio(gg,
  n)*ln2),("base58",ratio(gf,n)*ln2),("base85",ratio(
  gi,n)*ln2),("base16",ratio(gc,n)*ln2),("base32",
  ratio(gd,n)*ln2),("base64",ratio(gh,n)*ln2),("yenc"
  ,ratio(lG,n)*ln2),("xxe",ratio(nW,n)*ln2),("uue",ratio(
  nT,n)*ln2),("hqx",ratio(mL,n)*ln2),("hog",ratio(mK
  ,n)*ln2),("grp",ratio(mF,n)*ln2),("wad",ratio(nU,n)*ln2),
  ("pak",ratio(nl,n)*ln2),("zoo",ratio(n3,n)*ln2),("arc",
  ratio(lU,n)*ln2),("lha",ratio(mR,n)*ln2),("arj",ratio(
  lV,n)*ln2),("cab",ratio(l3,n)*ln2),("rar",ratio(nu
  ,n)*ln2),("ar",ratio(oz,n)*ln2),("cpio",ratio(j1,n)*ln2),
  ("tar",ratio(nM,n)*ln2),("7z",ratio(ha,n)*ln2),("zip",
  ratio(n1,n)*ln2),("zlib",ratio(lH,n)*ln2),("gzip",ratio(
  kt,n)*ln2),("xz",ratio(qA,n)*ln2),("bzip2",ratio(
  h6,n)*ln2),("lzx",ratio(m8,n)*ln2),("lznt1",ratio(
  iK,n)*ln2),("lzrw",ratio(kR,n)*ln2),("lzjb",ratio(
  kO,n)*ln2),("lzf",ratio(m0,n)*ln2),("lzma",ratio(
  kP,n)*ln2),("lzo",ratio(m5,n)*ln2),("snappy",ratio(
  he,n)*ln2),("lz4",ratio(mZ,n)*ln2),("zstd",ratio(
  lI,n)*ln2),("brotli",ratio(go,n)*ln2),("deflate",
  ratio(eY,n)*ln2),("lzss",ratio(kS,n)*ln2),("lzw",
  ratio(pB(ids)["total"],n)*ln2),("lz77",ratio(kS,n)*ln2),(
  "adaptive_huffman",ratio(eU(ids),n)*ln2),("elias_delta",
  ratio(q3["totals"]["delta"],n)*ln2),("elias_gamma",ratio(q3[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(q3["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",rM),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",rt),(
  "huffman",huff_l*ln2),("shannon_length",nD*ln2),("fixed_length",
  ra*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(rm+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  hJ*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qh),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  nV),("perks",gB(freqs,ratio(1,v))[0]),("laplace",
  gB(freqs,1.0)[0]),("jeffreys",gB(freqs,0.5)[0]),(
  "wolpert_wolf",gB(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",rE(freqs)["primary"])]+q7
 ld={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 r3=sd_b/ln2;entropy_comp=[]
 for label,val in q7:
  val_b=val if label in ld else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,r3)),r12(ratio(val_b-per_token,r3))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in p9]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];oR=mf=qW=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);oR+=ratio(count,v)
  mf+=ratio(k*count,n)
  mD=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);qW+=mD
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  pw=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=pw
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   oR),r12(mf),r12(mD),r12(qW),r12(pw),r12
   (cum_lz),r12(rz([occ_lengths[i]for i in idx])),r12(rz([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  qW+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(rz([occ_lengths[i
  ]for i in gt_idx])),r12(rz([first_pos[x]for x in gt]))))
 mc=(h_bits,per_token)
 gC=fY(x for x,f in freq.items()if f>=3);per_id=[]
 rR,rQ={},{}
 for ident in gC:
  f=freq[ident];p=ratio(f,n);nB= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;rH=list(ids);rH.remove(ident)
  qu=[x for x in ids if x!=ident]
  def leave(seq):
   qf=iw(seq)
   hb=(cD(qf)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(ee(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mc):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,pO=leave(rH);typ,qt=leave(qu)
  rR[ident]=qt[1]-mc[1];rQ[ident]=pO[1]-mc[1]
  jJ=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(nB),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(jJ),r12(ratio(jJ,b_lz)))+occ+typ)
 if gC:
  lX=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  qM=[fY(x for x in gC if test(rR[x]))for
   test in lX]
  mq=sorted(gC,key=lambda x:(-freq[x],repr(x)))
  oY=sorted(gC,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(rR[x]),r12(rQ[x])
    )
  eligible=(len(gC),stats4([rR[x]for x in gC]),
   stats4([rQ[x]for x in gC]),[(len(bd),bd)for bd in
   qM],[entry(x)for x in mq[:10]],[entry(x)for x in oY[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(ne(vals)),r12(rL(vals))]
  bands={"above_mean":fY(x for x,f in freq.items()if f*v>n),
   "at_mean":fY(x for x,f in freq.items()if f*v==n),
   "below_mean":fY(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"duodecary":di,"primary":r12(primary
  ),"variants":variants,"entropy_comp":entropy_comp,"richness_comp":
  richness_comp,"shares":shares,"spectrum":spectrum,"eligible":eligible,
  "summary":summary,"bands":bands}
def lx(ids):
 freq=iw(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def mk():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def ie():
 out=[]
 for text in mk():
  out+=re.findall(r"analyze_results identifier-duodecary-escape",text,
   flags=re.IGNORECASE)
 return out
def dh():
 return sum(len(re.findall(r"identifier-duodecary-escape",t,flags=re.
  IGNORECASE))for t in mk())
def test_analyze_results_identifier_duodecary_escape_total():
 ids=b8();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_duodecary_escape_maximum():
 ids=b8()
 assert max(iw(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gb(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_duodecary_escape_minimum():
 ids=b8()
 assert min(iw(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gb(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_duodecary_escape_plugin():
 rO=b1(b8())
 assert rO["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_duodecary_escape_primary():
 rO=b1(b8())
 assert rO["duodecary"]==EXPECTED_DUODECARY
 assert rO["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_DUODECARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","d_chars",
  "duodecary_digit_chars","backslash_chars","undecary_digit_chars",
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
 assert sum(prim[42][22][17][1])==3*prim[42][23];assert len(prim[42][22][17][1])==12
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_DUODECARY[1])==91
 assert EXPECTED_DUODECARY[1][0][0]=="duodecary"
 assert EXPECTED_DUODECARY[1][1][0]=="undecary"
 assert EXPECTED_DUODECARY[1][2][0]=="nonary"
 assert EXPECTED_DUODECARY[1][3][0]=="octonary"
 assert EXPECTED_DUODECARY[1][4][0]=="septenary"
 assert EXPECTED_DUODECARY[1][5][0]=="senary"
 assert EXPECTED_DUODECARY[1][6][0]=="quinary"
 assert EXPECTED_DUODECARY[1][7][0]=="quaternary"
 assert EXPECTED_DUODECARY[1][8][0]=="ternary"
 assert EXPECTED_DUODECARY[1][9][0]=="decimal"
 assert EXPECTED_DUODECARY[1][10][0]=="binary"
 assert EXPECTED_DUODECARY[1][11][0]=="hex"
 assert EXPECTED_DUODECARY[1][12][0]=="octal"
 assert EXPECTED_DUODECARY[1][13][0]=="shell"
 assert EXPECTED_DUODECARY[1][14][0]=="regex"
 assert EXPECTED_DUODECARY[1][15][0]=="js";assert EXPECTED_DUODECARY[1][16][0]=="css"
 assert EXPECTED_DUODECARY[1][17][0]=="hent"
 assert EXPECTED_DUODECARY[1][18][0]=="uesc"
 assert EXPECTED_DUODECARY[1][19][0]=="utf7"
 assert EXPECTED_DUODECARY[1][20][0]=="puny"
 assert EXPECTED_DUODECARY[1][21][0]=="pct";assert EXPECTED_DUODECARY[1][22][0]=="qp"
 assert EXPECTED_DUODECARY[1][23][0]=="base91"
 assert EXPECTED_DUODECARY[1][24][0]=="z85"
 assert EXPECTED_DUODECARY[1][25][0]=="base45"
 assert EXPECTED_DUODECARY[1][26][0]=="base62"
 assert EXPECTED_DUODECARY[1][27][0]=="base58"
 assert EXPECTED_DUODECARY[1][28][0]=="base85"
 assert EXPECTED_DUODECARY[1][29][0]=="base16"
 assert EXPECTED_DUODECARY[1][30][0]=="base32"
 assert EXPECTED_DUODECARY[1][31][0]=="base64"
 assert EXPECTED_DUODECARY[1][32][0]=="yenc"
 assert EXPECTED_DUODECARY[1][33][0]=="xxe"
 assert EXPECTED_DUODECARY[1][34][0]=="uue"
 assert EXPECTED_DUODECARY[1][35][0]=="hqx"
 assert EXPECTED_DUODECARY[1][36][0]=="hog"
 assert EXPECTED_DUODECARY[1][37][0]=="grp"
 assert EXPECTED_DUODECARY[1][38][0]=="wad"
 assert EXPECTED_DUODECARY[1][39][0]=="pak"
 assert EXPECTED_DUODECARY[1][40][0]=="zoo"
 assert EXPECTED_DUODECARY[1][41][0]=="arc"
 assert EXPECTED_DUODECARY[1][42][0]=="lha"
 assert EXPECTED_DUODECARY[1][43][0]=="arj"
 assert EXPECTED_DUODECARY[1][44][0]=="cab"
 assert EXPECTED_DUODECARY[1][45][0]=="rar";assert EXPECTED_DUODECARY[1][46][0]=="ar"
 assert EXPECTED_DUODECARY[1][47][0]=="cpio"
 assert EXPECTED_DUODECARY[1][48][0]=="tar";assert EXPECTED_DUODECARY[1][49][0]=="7z"
 assert EXPECTED_DUODECARY[1][50][0]=="zip"
 assert EXPECTED_DUODECARY[1][51][0]=="zlib"
 assert EXPECTED_DUODECARY[1][52][0]=="gzip";assert prim[42][22][7][0]=="d_count"
 assert prim[42][22][8][0]=="duodecary_digit_count"
 assert prim[42][22][9][0]=="backslash_count"
 assert prim[42][22][10][0]=="undecary_digit_count"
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
 assert EXPECTED_DUODECARY[1][53][0]=="xz"
 for row in EXPECTED_DUODECARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_DUODECARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_duodecary_escape_prefix():
 rows=EXPECTED_DUODECARY[3];prim=EXPECTED_DUODECARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_duodecary_escape_variants():
 rO=b1(b8())
 assert rO["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==41
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_duodecary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_duodecary_escape_comp():
 rO=b1(b8())
 assert rO["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==124
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["duodecary","undecary",
  "nonary","octonary","septenary","senary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert rO["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert rO["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_duodecary_escape_spectrum():
 rO=b1(b8())
 assert rO["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_duodecary_escape_eligible():
 rO=b1(b8())
 assert rO["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_duodecary_escape_elig_ids():
 oD=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);oD+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(oD)==EXPECTED_ELIGIBLE[0]
 assert len(set(oD))==len(oD);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(oD);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_duodecary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 oF=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert oF==sorted(oF)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_duodecary_escape_summary():
 rO=b1(b8())
 assert rO["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_duodecary_escape_bands():
 rO=b1(b8())
 assert rO["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_duodecary_escape_top_shares():
 ids=b8();assert lx(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_duodecary_escape_top10():
 freq=iw(b8())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_duodecary_escape_bottom10():
 freq=iw(b8())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_duodecary_escape_dist():
 freq=iw(b8())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_duodecary_escape_probes():
 gamma=0.5772156649015328606;assert abs(q0(1)+gamma)<1e-9
 assert abs(qr(1)-math.pi**2/6)<1e-9;assert eh(5)=="00101"
 assert ec(5)=="01101";assert em(4)=="101000"
 assert bt(1)==[0];assert bt(2)==[1]
 assert bt(3)==[0,0];assert bt(4)==[1,0]
 assert da(0)==8
 assert bK(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,0,
  0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bK(b"\x00","primary",64,b"\r\n")[0]==b"\\d000"
 assert bK(b"Hello","primary",64,b"\r\n")[0]==b"\\d060\\d085\\d090"b"\\d090\\d093"
 assert bK(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bK(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]==b"\\d0\\d1\\dA\\d193"
 assert bK(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bK(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bK(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bK(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bK(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bK(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\d078\\d000"
 assert aR(b"\\d000\r\n","primary",64,b"\r\n",[5])==b"\x00"
 assert aR(b"\\d060\\d085\r\n","primary",64,b"\r\n",[
  10])==b"He"
 assert aR(b"\\d193\r\n","primary",64,b"\r\n",[5])==b"\xff"
 assert aR(b"\\d194\r\n","primary",64,b"\r\n",[5])is None
 assert aR(b"\\dBBB\r\n","primary",64,b"\r\n",[5])is None
 assert aR(b"\\d00a\r\n","primary",64,b"\r\n",[5])is None
 assert aR(b"\\d00b\r\n","primary",64,b"\r\n",[5])is None
 assert aR(b"\\d00C\r\n","primary",64,b"\r\n",[5])is None
 assert aR(b"\\x000\r\n","primary",64,b"\r\n",[5])is None
 assert aR(b"d000\r\n","primary",64,b"\r\n",[4])is None
 assert aR(b"\\d00\r\n","primary",64,b"\r\n",[4])is None
 assert aR(b"\\d0\\d1\\dA\\d193\r\n","minimal",64,
  b"\r\n",[14])==b"\x00\x01\x0a\xff"
 assert aR(b"\\d00\r\n","minimal",64,b"\r\n",[4])is None
 assert aR(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[10
  ])==b"\x00\xff"
 assert aR(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aR(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aR(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aR(b"\\8000\\8377\r\n","octesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aR(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aR(b"\\7000\\7513\r\n","septesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aR(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aR(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aR(b"\\t100111\r\n","ternesc",64,b"\r\n",[8])is None
 assert bK(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aR(b"\\50000\\52010\r\n","quinesc",64,b"\r\n"
  ,[12])==b"\x00\xff"
 assert bK(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aR(b"\\q0000\\q3333\r\n","quatesc",64,b"\r\n"
  ,[12])==b"\x00\xff"
 assert aR(b"Hi&<>$'\\d078\\d000\r\n","chrprint",64,
  b"\r\n",[17])==b"Hi&<>$'\\\x00"
 assert aR(b"\\d000 \r\n","primary",64,b"\r\n",[6])is None
 assert aR(b"\\d000\t\r\n","primary",64,b"\r\n",[6])is None
 assert aR(b"\xff\\d000\r\n","primary",64,b"\r\n",[6]
  )is None
 l5=bK(b"foob","check",64,b"\r\n")
 p2=aR(l5[0]+b"\r\n","check",64,b"\r\n",
  [len(r)for r in l5[3]])
 assert p2[:4]==b"foob";assert len(p2)==8
 single=ee(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["duodecary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["duodecary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("d_count",single["data_bytes"])
 assert single["fields"][8]==("duodecary_digit_count",3*single[
  "data_bytes"])
 assert single["fields"][9]==("backslash_count",single["data_bytes"])
 assert single["fields"][10]==("undecary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",3*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=ee(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"];core=ee(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 pt=ee([f"x{i}"for i in range(70)]);assert pt["chunks"]==1
 assert pt["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"unesc"},{"alphabet_mode":"nonesc"},{"alphabet_mode":
  "octesc"},{"alphabet_mode":"septesc"},{"alphabet_mode":"senesc"},{
  "alphabet_mode":"quinesc"},{"alphabet_mode":"quatesc"},{"alphabet_mode"
  :"ternesc"},{"alphabet_mode":"descesc"},{"alphabet_mode":"dent"},{
  "alphabet_mode":"binesc"},{"alphabet_mode":"hexesc"},{"alphabet_mode":
  "octalesc"},{"alphabet_mode":"shellesc"},{"alphabet_mode":"regexesc"},{
  "alphabet_mode":"jsesc"},{"alphabet_mode":"cssesc"},{"alphabet_mode":
  "hent"},{"alphabet_mode":"chrprint"},{"alphabet_mode":"check"},{
  "line_mode":"lf"},{"label_mode":"longer"},{"container_mode":
  "no_header_footer"},{"container_mode":"header_footer_excluded"},{
  "container_mode":"crlfs_excluded"},{"container_mode":"data_only"},{
  "data_mode":"byte8"},{"data_mode":"utf8"},{"data_mode":"dictionary"}):
  assert ee(seq,**kw)["decode_ok"]is True,kw
 assert g6(seq)["decode_ok"]is True
 assert dr(seq)["decode_ok"]is True
 assert hj(seq)["decode_ok"]is True
 assert lm(seq)["decode_ok"]is True
 assert le(seq)["decode_ok"]is True;assert rl(seq)["decode_ok"]is True
 assert oP(seq)["decode_ok"]is True;assert mH(seq)["decode_ok"]is True
 assert nq(seq)["decode_ok"]is True;assert pV(seq)["decode_ok"]is True
 assert hV(seq)["decode_ok"]is True;assert qB(seq)["decode_ok"]is True
 assert hQ(seq)["decode_ok"]is True
 assert hQ(seq)["decode_ok"]is True
 assert hS(seq)["decode_ok"]is True;assert qx(seq)["decode_ok"]is True
 assert pU(seq)["decode_ok"]is True;assert oA(seq)["decode_ok"]is True
 assert oB(seq)["decode_ok"]is True;assert oH(seq)["decode_ok"]is True
 assert p1(seq)["decode_ok"]is True;assert qL(seq)["decode_ok"]is True
 assert md(seq)["decode_ok"]is True
 assert i2(seq)["decode_ok"]is True;assert qC(seq)["decode_ok"]is True
 assert n2(seq)["decode_ok"]is True;assert mG(seq)["decode_ok"]is True
 assert sn(seq)["decode_ok"]is True;assert jO(seq)["decode_ok"]is True
 assert pC(seq)["decode_ok"]is True;assert kQ(seq)["decode_ok"]is True
 assert m3(seq)["decode_ok"]is True;assert py(seq)["decode_ok"]is True
 assert m4(seq)["decode_ok"]is True;assert pA(seq)["decode_ok"]is True
 assert i7(seq)["decode_ok"]is True;assert pv(seq)["decode_ok"]is True
 assert n4(seq)["decode_ok"]is True
 assert h5(seq)["decode_ok"]is True
 assert gA(seq)["decode_ok"]is True
 assert m7(seq)["decode_ok"]is True;assert qK(seq)["decode_ok"]is True
 assert eU(seq)==qK(seq)["total"];empty=b1([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["duodecary"][3]==()
 p5=b1(["a"]*20);assert p5["eligible"][0]==1
 assert p5["plugin"][0]==0.0;assert p5["primary"]>0.0
 nf=["a","b","a","c","a","b"];mixed=b1(nf)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert rK(seq)["decode_ok"]is True
 assert iy(seq)["decode_ok"]is True
 assert nL(seq)["decode_ok"]is True;assert nt(seq)["decode_ok"]is True
 assert j6(seq)["decode_ok"]is True;assert pB(seq)["decode_ok"]is True
def test_analyze_results_identifier_duodecary_escape_first_last():
 ids=b8();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert ie()==EXPECTED_DOC_ANCHORS
 assert dh()==EXPECTED_DOC_OCCURRENCES
