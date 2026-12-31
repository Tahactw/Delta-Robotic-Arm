"""Static parity contract (#8954): scripts/analyze_results.py identifier-tetradecary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_tetradecary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_tetradecary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_TETRADECARY,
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
def cf():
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
def iE(ids):
 return Counter(ids)
def gj(ids,target):
 return sorted(x for x,f in iE(ids).items()if f==target)
def nm(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def rH(vals):
 return sum(vals)/len(vals)if vals else 0.0
def rT(vals):
 if not vals:
  return 0.0
 mu=rH(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(rH(vals)),r12(nm(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def cJ(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def q8(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def qA(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def rM(freqs,n=None,v=None,js=None,m7=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if m7 is None:
  m7=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,m7):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=q8(big_a+1)-sum(((f+a)/big_a)*q8(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);rD=rows[0]if rows else None
 for r in rows:
  if rD is None or r["w"]>rD["w"]:
   rD=r
 return{"rows":rows,"primary":primary,"map":rD,"n":n,"v":v}
hw=0.5772156649015328606
def cG(k):
 pk=sum(1/j for j in range(1,k));psi_k= -hw+pk
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 pp=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*pp
def cH(freq):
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
def dk(ids):
 freq=iE(ids);n,v=len(ids),len(freq)
 kg=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 i3=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kg],[(label,0.0)for label in
   i3],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=cJ(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 rQ=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+cG(f))for f in freq.
  values())
 oV=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=oV*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  pC=0.0
  for ident,f in freq.items():
   r1=dict(freq);r1[ident]-=1;pC+=(f/n)*cJ(r1)
  mW=n*h-(n-1)*pC
 else:
  mW=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 ri=[("miller_madow",h+corr),("panzeri_treves",rQ),(
  "grassberger",grassberger),("hausser_strimmer",cH(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",mW)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 r9=sum(1 for f in freq.values()if f>10)
 q5=sum(1 for f in freq.values()if 2<=f<=10)
 jY=(r9+q5/theta if theta>0 else float(v))
 if oV>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/oV*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/oV+v1/oV*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 iH=(v/oV if oV>0 else float(v))
 qi=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",jY),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  iH),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return ri,qi,sd_b
def gJ(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=q8(big_a+1)-sum(((f+beta)/big_a)*q8(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def fK(freqs,r3):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or r3>=1:
  return 0.0
 return-sum((1-r3)*(f/n)*math.log((1-r3)*(f/n))for f in freqs)
def su(freqs,r3,split):
 base=fK(freqs,r3)
 if r3>0 and split>0:
  return base+r3*math.log(split/r3)
 return base
def lM(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);r3=v1/(n+v1)if n+v1>0 else 0.0
 return(fK(freqs,r3),su(freqs,r3,v1),r3)
def kh(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def im(ps,qs):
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
def kn_qs(freqs,o2=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=o2*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-o2,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fr(freq):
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
 _,_,_,_,c1,c2,c3=fr(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def kP(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kh(qs),kh(qms),lam
def gV(freq):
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
def kO(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kh(jm_qs(freqs)),gV(freq))
def pr(freq,nV=5,o2=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>nV for f in freqs];q6=n if n_q is None else n_q
 qs=[(f-o2)/q6 if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);r3=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sf=sum(u for u,s in zip(lower,seen)if not s)
  alpha=r3/sf if sf else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kh(qs),"alpha":alpha,"r":r3,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def gU(freq):
 raw=pr(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,nV=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>nV for f in freqs];q6=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/q6 if s and q6 else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kh(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def lv(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def ez(freq,kmax=10,qG=False,use_z=True,je=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 pV=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(pV):
  q=pV[idx-1]if idx else 0;t=(pV[idx+1]if idx+1<len(pV)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in pV if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if je is not None:
  b=je;a=rH([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if qG else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=rH(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def nK(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sd(freq,kmax=10,qG=False,use_z=True,je=None,
 r3=None,o2="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=ez(freq,kmax=kmax,qG=
  qG,use_z=use_z,je=je)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if r3 is None else r3
 def pf(k):
  if o2=="none":
   return float(k)
  if o2=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return nK(k,b)
 fstars=[pf(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kh(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jb(freq):
 raw=sd(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def cI(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def gT(sv):
 items=sorted(sv.items())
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
def bw(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hl(freq):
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
def dw(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=gT(freq);h_bits=cJ(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def e1(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mc(x):
 return math.ceil(math.log2(x))if x>1 else 0
def kV(seq):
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
def rz(seq,lL=None):
 parse=kV(seq);v=(len(set(seq))if lL is None else lL)
 literal=mc(max(v,1))
 bits=sum(mc(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mc(max(parse["dict_size"],1))
 return parse,float(bits)
def rA(seq):
 n=len(seq);freq=iE(seq)
 h_bits=(cJ(freq)/math.log(2)if n else 0.0);parse,bits=rz(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def lB(x):
 return(1,x)if isinstance(x,str)else(0,x)
def i9(seq):
 sent="__sentinel__";rV=set(seq)
 while sent in rV:
  sent+="_"
 return sent
def hr(ranks):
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
def bN(ranks):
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
def lc(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def r8(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bx(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def oO(seq,fA="first",pP=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=lB)
 if fA=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=bN([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=i9(seq);ext=seq+[sent]
  if fA=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hr([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=r8(last)
 if pP is not None:
  g5=list(pP)
 elif sent is not None:
  g5=[sent]+alphabet
 else:
  g5=alphabet
 mtf=lc(last,g5)
 h_mtf_bits=bx(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bx(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 mj=[];idx=primary_index
 for _ in range(m):
  mj.append(last[idx]);idx=lf[idx]
 r0=mj[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  r0==ext,}
def p6(seq,nl=2,method="C",lI=True,pN=None):
 seq=list(seq);n=len(seq);sp=len(set(seq))
 sq=(sp if pN is None else pN)
 contexts={o:{}for o in range(nl+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;iX=None
  for order in range(nl,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();q2=contexts[order].get(ctx)
   if not q2:
    escape_counts[order]+=1
    continue
   total=sum(q2.values());distinct=len(q2);c=q2.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;iX=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if iX is None:
   iX= -1;prob*=(1/sq if sq>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(iX)
  if lI or iX<0:
   top=nl
  else:
   top=iX
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   q2=contexts[order].setdefault(ctx,Counter());q2[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def m8(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def oY(seq,nk=2,alpha=0.5,prior=0.5,jS=None):
 seq=list(seq);n=len(seq);sp=len(set(seq))
 so=(sp if jS is None else jS);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def rL(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nk,t)+1)]
  for ctx in path:
   rL(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*so)if so>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  i4=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if so>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*so))
  mf=None;me=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nk:
    new_pw=node["log_pe"]
   else:
    if mf is not None:
     node["sum_child"]+=(me-mf)
    new_pw=m8(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mf,me=old_pw,new_pw
  delta=nodes[()]["log_pw"]-i4;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def pS(node,depth,nk=2,prior=0.5):
 if depth==nk:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def i1(seq,tie="min_repr",j8="overlap",nV=2,cap=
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
  if j8=="nonoverlap":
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
  if best<nV:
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
def e9(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return e9(a,rules)+e9(b,rules)
def ew(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=i1(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mc(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def o4(seq,alpha0=0.5,nV=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def np(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[np(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  bO=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=nV and(not guard or bO>st["tc"][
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
def nA(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def f6(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def op(freq,m,alloc="primary"):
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
def nC(seq,m=None,alloc="primary",ef="asc",rm=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=iE(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if ef=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=f6(freq)
 q=op(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nr=(list(range(n))if rm else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nr:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;ra=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*ra+math.log2(x_final)
 else:
  total_bits=float(8*(ra+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qt=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qt[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qt[slot]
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
 pa=list(reversed(seq))if rm else list(seq)
 decode_ok=bool(ok and decoded==pa)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":ra,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":ra-len
  (stack),"decoded":decoded}
def f7(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def nT(seq,table_l=None,alloc="primary",ef="asc",
 rm=False,end_state=None,ho=None,spread=2654435761):
 seq=list(seq);freq=iE(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if ef=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=f6(freq)
 q=op(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=f7(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nr=(list(range(n))if rm else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nr:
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
 initial=cur;ra=sum(nb_by_pos)
 if ho is None:
  ho=r_bits
 total_bits=float(ho+ra)if n else 0.0;stack=list(emitted)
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
 pa=list(reversed(seq))if rm else list(seq)
 decode_ok=bool(ok and decoded==pa and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":ra,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":ra if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fi(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fh(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fi(m)
 return q+1+(b-1 if rem<cutoff else b)
def dv(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fi(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def fx(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return f6(freq)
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
def iG(ids,nB="freq_desc",rl=None,unary="zeros_one"):
 ids=list(ids);freq=iE(ids);order=fx(ids,freq,nB)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rl is not None:
  m_star=rl
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fh(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fh(r,m_star)for r in occ_ranks]
 codewords={x:dv(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fi(m_star);ok=True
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
def dr(v):
 return 2*(v.bit_length()-1)+1
def dq(v):
 fl=v.bit_length()-1
 return dr(fl+1)+fl
def dt(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fd(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def ep(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def el(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return ep(fl+1)+suffix
def et(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def bP(v):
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
def eC(v):
 return"0"*(v-1)+"1"
hv=(("delta",el,dq),("gamma",
 ep,dr),("omega",et,dt)
 ,("fibonacci",bP,fd),("unary",eC,
 lambda v:v))
def eN(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def eM(bits,pos):
 head,pos=eN(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def eO(bits,pos):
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
dD={"delta":eM,"gamma":eN,"omega":
 eO}
def ke(ids,nB="freq_desc",offset=0):
 ids=list(ids);freq=iE(ids);order=fx(ids,freq,nB)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in hv:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=dD[label](bits,pos)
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
def lm(freq,limit=10,mX=False,qw=False,
 eq=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mc(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=f6(freq);rank={x:i for i,x in enumerate(asc)}
 def sg(x):
  return-rank[x]if qw else rank[x]
 sh=[(freq[x],0,sg(x),x)for x in asc]
 sh.sort(key=lambda t:(t[0],t[1],t[2]))
 if eq:
  queue=sorted(sh,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sh)
 for _level in range(used,1,-1):
  p1=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];p1.append((a[0]+b[0],1,len(p1),(a,b)))
  merged=sh+p1
  merged.sort(key=lambda t:(t[0],-t[1]if mX else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def rS(ids,limit=10,**kw):
 ids=list(ids);freq=iE(ids)
 lengths,feasible,used=lm(freq,limit,**kw);codewords={}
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
od="\uffffNYT"
def oo(counts,distinct,le,iL,fm):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fm is not None:
   weight=counts.get(x,0)+(fm or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if iL:
  heap.append((le,0,od,len(distinct),("leaf",od)))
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
def jw(seq,bitstring,distinct,width,kM,le,
 lu,fm):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rr=(lu or fm is not None or len(counts)<v)
  root,_paths,qQ=oo(counts,distinct,le,rr,
   fm)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==od:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(kM):
    return False,pos,len(bitstring)-pos
   symbol=kM[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def qS(seq,le=1.0,lu=False,iM="id_asc",
 jk=False,fJ=False,fm=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jk:
  width=mc(v+1)
 else:
  width=mc(v)
 if iM=="first":
  kM=[]
  for x in seq:
   if x not in kM:
    kM.append(x)
 else:
  kM=list(distinct)
 po={x:i for i,x in enumerate(kM)};counts={};rows=[];l8=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  i5=x in counts;gE=counts.get(x,0)
  if fJ:
   counts[x]=gE+1
  rr=(lu or fm is not None or len(counts)<v)
  _root,paths,qQ=oo(counts,distinct,le,rr,
   fm)
  if i5:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fm is not None or i5 or fJ:
   code=paths[x]
   if i5:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   pU=paths[od];fixed=format(po[x],"b").zfill(width)if width else""
   code=pU+fixed;split[0]+=len(pU);split[1]+=width
  if not i5:
   first_bits[x]=len(code)
  cum+=len(code);l8.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,i5,gE,code,len(code),cum))
  if not fJ:
   counts[x]=gE+1
 bitstring="".join(l8)
 fk=(lu or fm is not None or len(counts)<v)
 _root,final_paths,final_depths=oo(counts,distinct,le,
  fk,fm)
 if fJ:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=jw(seq,bitstring,distinct,width,
   kM,le,lu,fm)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def e2(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mc(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;rp=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,od,v,nyt))
  rp(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);oS=c1 or c2
   if oS:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    oS))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def jI(seq,i,window,max_len,overlap,jh):
 n=len(seq);oM,best_d=0,0;rF=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=rF if overlap else min(rF,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>oM or(jh and ell==oM and ell>0):
   oM,best_d=ell,d
   if oM==rF and not jh:
    break
 return oM,best_d
def ng(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jh=False,gW=True,k8=True,fp=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mc(v)if v>1 else 0;kT=(1 if gW else 0)+width
 mq=mc(window)if window>1 else 0
 pu=mc(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,qP=jI(seq,i+1,window,max_len,overlap,jh
    )
   if o7>=ell+1:
    gL=True
  if gL:
   charge=kT;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if k8 else 0)+mq+pu);cum+=charge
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
def f0(seq,order):
 freq=iE(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return f6(freq)
def k1(codes,initial,offset=0,cap=None,oQ=None,k9=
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
  out.extend(cur);skip=(k9 is not None and len(prev)>=k9)
  if not skip:
   if cap is not None and oQ=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and oQ=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def pJ(seq,order="sorted",offset=0,cap=None,oQ=None,
 k9=None,lN="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=f0(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if k9 is not None and len(w)>=k9:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and oQ=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and oQ=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,qR,rK in raw:
  if lN=="fixed_final":
   width=mc(max(2,final_size))
  elif lN=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mc(vv))
  elif lN=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mc(rK+1))
  else:
   width=max(1,mc(rK))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,rK),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,rK))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=k1([e[2]for e in emissions],initial,offset=offset,cap=cap,
  oQ=oQ,k9=k9)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bm(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);lJ=limit if feasible else mc(m)
 order={x:i for i,x in enumerate(alphabet)}
 sh=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sh)
 for _level in range(lJ,1,-1):
  p1=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];p1.append((a[0]+b[0],1,len(p1),(a,b)))
  queue=sorted(sh+p1,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def jz(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def gI(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jh=False,header_mode="primary",iq=4,pL=15,
 pe=False,kz=False,oR=False,gY=False,
 cd=None):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if gY:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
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
 if oR:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bm(freq,alphabet,pL)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=jz(lengths,alphabet)
  pA={x:codes[x]for x in ll_alphabet if x in codes}
  kd={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pe:
   w_ll=mc(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bm(ll_freq,ll_alphabet,pL)
  if kz:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bm(dist_freq,dist_alphabet,pL)
  pA=jz(ll_lengths,ll_alphabet)
  kd=jz(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif oR:
  header=3+iq*len(alphabet)
 else:
  kU=(len(ll_alphabet)if cd is None else
   cd)
  header=(3+iq*kU+iq*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;jT=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   jT.append(pA[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);jT.append(pA[("len",ell)])
   jT.append(kd[arg])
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
 jT.append(pA[("eob",)]);bits="".join(jT)
 rev_ll={c:x for x,c in pA.items()}
 qg={c:x for x,c in kd.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qg),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qg:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qg[hit_d]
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
def cS(seq,pos,fe,mode):
 if mode=="single":
  return 0
 if fe:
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
  if fe:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bD(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def ie(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jh=False,gD="primary",nG=4,iq=4
 ,header_mode="primary",pL=15,gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if gY:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 gC=[];rR=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rR.append((start,arg))
  else:
   nN=rR[0][0]if rR else start
   gC.append((nN,list(rR),ell,arg));rR=[]
 if rR:
  gC.append((rR[0][0],list(rR),0,0))
 n_ctx=bD(gD);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fe=True
 for _start,lits,_ell,_d in gC:
  for pos1,sym in lits:
   ctx=cS(seq,pos1-1,fe,gD);fe=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bm(lit_freq[c],distinct,64 if pL is
  None else pL)for c in range(n_ctx)]
 m3=[jz(lit_lengths[c],distinct)for c in range(n_ctx)]
 mh=sorted({(len(lits),ell)for _s,lits,ell,_d in gC})
 cmd_alphabet=mh+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in gC:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bm(cmd_freq,cmd_alphabet,64 if pL is
  None else pL)
 mg=jz(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(nG)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*nG;explicit=0;gA=[]
 for _s,_lits,ell,d in gC:
  if not ell:
   gA.append(None)
   continue
  if nG and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;gA.append(sym)
  if nG:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:nG]
 dist_lengths=bm(dist_freq,dist_alphabet,64 if pL
  is None else pL)
 kd=jz(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+iq*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;jT=[]
 for idx,(start,lits,ell,d)in enumerate(gC,1):
  pair=(len(lits),ell);q0=cmd_lengths[pair];jT.append(mg[pair])
  py=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   py.append(ln);jT.append(m3[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  o3=0
  if ell:
   sym_d=gA[idx-1];o3=dist_lengths[sym_d]
   jT.append(kd[sym_d]);j7=start+len(lits)
   for j in range(ell):
    allocated[j7-1+j]+=(q0+o3)/ell
    covered_counts[seq[j7-1+j]]+=1
  charge=q0+sum(py)+o3;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),q0,
   o3,tuple(py),sum(py),charge,payload))
  gF=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);gF+=seq[cs-1:cs-1+ell]
  for x in set(gF):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 jT.append(mg[("eob",)]);bits="".join(jT)
 r4={c:x for x,c in mg.items()}
 r5=[{c:x for x,c in codes.items()}for codes in m3]
 qg={c:x for x,c in kd.items()}
 rE=max((len(c)for c in r4),default=0)
 rG=[max((len(c)for c in rev),default=0)for rev in r5]
 pM=max((len(c)for c in qg),default=0)
 def qb(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;o1=[];b7=True
 while True:
  sym,pos2=qb(r4,pos,rE)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if gD=="single":
    ctx=0
   elif b7:
    base=0;ctx=(2*base+(len(decoded)%2)if gD=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if gD=="primary":
     ctx=base
    elif gD=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   b7=False;lit,pos2=qb(r5[ctx],pos,rG[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qb(qg,pos,pM)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(o1):
     ok=False
     break
    d=o1[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if nG:
    o1=[d]+[x for x in o1 if x!=d];o1=o1[:nG]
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
def jB(sv,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 sk=sum(sv.get(x,0)for x in alphabet)
 if rest<=0 or sk<=0:
  return q
 raw={x:rest*sv.get(x,0)/sk for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-sv.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oc(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jh=False,nG=3,fse_l=4096,gX="fse",
 iq=4,header_mode="primary",pL=15,gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if gY:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qo=[];rR=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rR.append((start,arg))
  else:
   nP=rR[0][0]if rR else start
   qo.append((nP,list(rR),ell,arg));rR=[]
 if rR:
  qo.append((rR[0][0],list(rR),0,0))
 fn=[];iP=[]
 for _s,lits,_ell,_d in qo:
  for pos1,sym in lits:
   fn.append(pos1);iP.append(sym)
 lit_n=len(iP);lit_freq=Counter(iP);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=jB(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,64 if pL is
   None else pL)
  for pos1,sym in zip(fn,iP):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  iF=list(iP);fse_ok=True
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
   x=iP[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fn[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;iF=[]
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
   iF.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and iF==iP and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qo})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qo);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qo if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qo if ell);ring=[]
 ring_hits=[0]*nG;explicit=0;repeat_n=0;lx=[]
 for _s,_lits,ell,d in qo:
  if not ell:
   lx.append(None)
   continue
  if nG and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  lx.append(sym)
  if nG:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:nG]
 lj={s for s in lx if s}
 of_alphabet=([("R",k+1)for k in range(nG)if("R",k+1)in lj
  ]+sorted((s for s in lj if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in lx if s)
 limit=64 if pL is None else pL
 ll_lengths=bm(ll_freq,ll_alphabet,limit)
 ml_lengths=bm(ml_freq,ml_alphabet,limit)
 of_lengths=bm(of_freq,of_alphabet,limit)
 pA=jz(ll_lengths,ll_alphabet)
 pO=jz(ml_lengths,ml_alphabet)
 pX=jz(of_lengths,of_alphabet)
 b9=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+iq*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*b9)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qm=0;ka=0;jT=[];ix=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qo,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=lx[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+ix
  if ell:
   j7=start+ll
   for j in range(ell):
    allocated[j7-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[j7-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;ka+=charge
  qm+=ll_len+ml_len+of_len;jT.append(pA[ll])
  if ell:
   jT.append(pO[ell]);jT.append(pX[of_sym])
  j5=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,j5,lit_nb,ll_len,ml_len,
   of_len,charge,ka))
  gF=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gF+=seq[cs-1:cs-1+ell]
  for x in set(gF):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qm+=eob_len;jT.append(pA[("eob",)])
 bits="".join(jT);payload=lit_bits+qm
 rev_ll={c:x for x,c in pA.items()};rev_ml={c:x for x,c in pO.items()}
 rev_of={c:x for x,c in pX.items()}
 def qb(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];m5=list(iF);pos=0;ok=fse_ok;o1=[]
 while ok:
  sym,pos2=qb(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(m5):
   ok=False
   break
  decoded.extend(m5[:ll]);m5=m5[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qb(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qb(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(o1):
    ok=False
    break
   d=o1[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if nG:
   o1=[d]+[x for x in o1 if x!=d];o1=o1[:nG]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not m5 and pos==qm==len(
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
def pD(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jh=False,g7=16,gX="fixed",lE=
 8,header_mode="primary",gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 width_v=max(1,mc(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gY:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qo=[];rR=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rR.append((start,arg))
  else:
   nP=rR[0][0]if rR else start
   qo.append((nP,list(rR),ell,arg));rR=[]
 if rR:
  qo.append((rR[0][0],list(rR),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qo for _p,sym in lits)
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def mH(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ka=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qo,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*mH(ll);ml_ext=8*mH(ell-4)if ell else 0
  pY=g7 if ell else 0
  charge=(lE+ll_ext+ml_ext+pY+lit_bits);ka+=charge
  split["token"]+=lE;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=pY;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   j7=start+ll;per=(lE+ll_ext+ml_ext+pY)/ell
   for j in range(ell):
    allocated[j7-1+j]+=per;covered_counts[seq[j7-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,lE,lit_bits,ll_ext,ml_ext,
   pY,charge,ka))
  gF=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;gF+=seq[cs-1:cs-1+ell]
  for x in set(gF):
   covering_counts[x]+=1
 payload=ka;decoded=[]
 m5=[sym for _s,lits,_e,_d in qo for _p,sym in lits];ok=True
 for _start,lits,ell,d in qo:
  ll=len(lits)
  if ll>len(m5):
   ok=False
   break
  decoded.extend(m5[:ll]);m5=m5[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not m5)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jf(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jh=False,mk="cheapest",gX="fixed",
 fu="primary",qx="primary",gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 width_v=max(1,mc(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gY:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mA=[];rR=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rR.append((start,arg))
  else:
   if rR:
    mA.append((rR[0][0],list(rR),0,0));rR=[]
   mA.append((start,[],ell,arg))
 if rR:
  mA.append((rR[0][0],list(rR),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mA for _p,sym in lits)
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nS(ll):
  if qx=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def ik(ell,d):
  if mk=="copy2":
   return 24,"copy_2"
  if mk=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fu!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ka=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(mA,1):
  if lits:
   ll=len(lits);tag=8*nS(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ka+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ka))
   gF=[sym for _p,sym in lits]
  else:
   charge,label=ik(ell,d);ka+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ka))
   gF=seq[start-1:start-1+ell]
  for x in set(gF):
   covering_counts[x]+=1
 payload=ka;decoded=[]
 m5=[sym for _s,lits,_e,_d in mA for _p,sym in lits];ok=True
 for _start,lits,ell,d in mA:
  ll=len(lits)
  if ll>len(m5):
   ok=False
   break
  decoded.extend(m5[:ll]);m5=m5[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not m5)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def pI(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jh=False,mk="cheapest",gX="fixed",
 header_mode="primary",qx="primary",gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 width_v=max(1,mc(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gY:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 mA=[];rR=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   rR.append((start,arg))
  else:
   if rR:
    mA.append((rR[0][0],list(rR),0,0));rR=[]
   mA.append((start,[],ell,arg))
 if rR:
  mA.append((rR[0][0],list(rR),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in mA for _p,sym in lits)
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nS(ll):
  if qx=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def ik(ell,d):
  if mk=="medium":
   return 24,"medium_copy"
  if mk=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 kG=0
 if header_mode!="excluded":
  kG=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ka=0
 split={"header":kG//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":kG//2}
 for idx,(start,lits,ell,d)in enumerate(mA,1):
  if lits:
   ll=len(lits);tag=8*nS(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ka+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ka))
   gF=[sym for _p,sym in lits]
  else:
   charge,label=ik(ell,d);ka+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ka))
   gF=seq[start-1:start-1+ell]
  for x in set(gF):
   covering_counts[x]+=1
 payload=ka;decoded=[]
 m5=[sym for _s,lits,_e,_d in mA for _p,sym in lits];ok=True
 for _start,lits,ell,d in mA:
  ll=len(lits)
  if ll>len(m5):
   ok=False
   break
  decoded.extend(m5[:ll]);m5=m5[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=kG+payload;ok=bool(ok and decoded==seq and not m5)
 return{"total":total,"header":kG,"preamble":kG,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nd(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jh=False,qc=4,gX="fixed",header_mode=
 "primary",gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 width_v=max(1,mc(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gY:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;kF=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ka=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];nF= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;gF=[arg]
  else:
   d=arg;pv=mc(ell)
   if qc>0 and d in ring:
    nF=ring.index(d);charge=4+pv;split["rep_match"]+=charge
   else:
    nF= -1;charge=20+pv;split["explicit_match"]+=charge
   if qc>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qc:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   gF=seq[start-1:start-1+ell]
  ka+=charge
  elements.append((idx,kind,start,ell,d,nF,charge,ka))
  for x in set(gF):
   covering_counts[x]+=1
 payload=ka;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=kF+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":kF,"preamble":kF,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def pG(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jh=False,r6=32,gX="fixed",header_mode=
 "primary",nV=8,gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 width_v=max(1,mc(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gY:
   raw.append(("literal",i));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<r6):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ka=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hd=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hd;split["control"]+=8;split["literal_payload"]+=hd
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   gF=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,ka+charge))
  else:
   _k,start,d,ell=item
   if ell<=nV:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gF=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,ka+charge))
  ka+=charge
  for x in set(gF):
   covering_counts[x]+=1
 payload=ka;decoded=[];ok=True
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
def nc(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jh=False,block=8,gX="fixed",header_mode=
 "primary",match_charge=16,gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 width_v=max(1,mc(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gY:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rt=len(raw)
 blocks=(rt+block-1)//block if rt else 0;full_blocks=rt//block
 partial_items=rt%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ka=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  ib=block if idx<=full_blocks*block else partial_items
  k7=8.0/ib if ib else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+k7
   allocated[start]+=charge;gF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+k7;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gF=seq[start:start+ell]
  ka+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ka if ka!=int(ka)else int(
   ka)))
  for x in set(gF):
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
def nf(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jh=False,block=8,gX="fixed",header_mode=
 "primary",match_charge=16,gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 width_v=max(1,mc(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if gY:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=jI(seq,i,window,max_len,overlap,jh)
  gL=ell<min_match
  if lazy and not gL and i+1<n:
   o7,_dn=jI(seq,i+1,window,max_len,overlap,jh)
   if o7>=ell+1:
    gL=True
  if gL:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rt=len(raw)
 blocks=(rt+block-1)//block if rt else 0;full_blocks=rt//block
 partial_items=rt%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ka=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  ib=block if idx<=full_blocks*block else partial_items
  k7=8.0/ib if ib else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+k7
   allocated[start]+=charge;gF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+k7;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gF=seq[start:start+ell]
  ka+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ka if ka!=int(ka)else int(
   ka)))
  for x in set(gF):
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
def fZ(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def kY(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jh=False,block=8,gX="fixed",header_mode=
 "primary",match_charge=16,gY=False,ca=None):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 width_v=max(1,mc(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if gY:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=ca if ca else fZ(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=jI(chunk,i,eff_w,cap,overlap,jh);gL=ell<min_match
   if lazy and not gL and i+1<len(chunk):
    lb2=ca if ca else fZ(i+1)
    o7,_dn=jI(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jh)
    if o7>=ell+1:
     gL=True
   if gL:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if gX=="huffman":
  lit_lengths=bm(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 dy=[0]*len(chunks)
 for item in raw:
  dy[item[0]]+=1
 blocks=sum((c+block-1)//block for c in dy)
 full_blocks=sum(c//block for c in dy)
 partial_blocks=sum(1 for c in dy if c%block)
 partial_items=dy[-1]%block if dy else 0;oU=Counter()
 ic=[];kN=[]
 for item in raw:
  ci=item[0];he=oU[ci];oU[ci]+=1;bi=he//block
  kN.append((ci,bi))
 ia=Counter(kN);block_starts=[];i6=set()
 for item,key in zip(raw,kN):
  if key not in i6:
   i6.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ka=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 ev=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  k7=8.0/ia[kN[idx-1]]
  gS=(16.0/dy[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+k7+gS;allocated[start]+=charge
   gF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+k7+gS
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gF=seq[start:start+ell]
  ev[ci]+=base;ka+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),ka if ka!=int(ka)else
   int(ka)))
  for x in set(gF):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  qV=(dy[ci]+block-1)//block
  ev[ci]+=8*qV+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),dy[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),ev[ci])for ci in range(len(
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
def lX(of,ring,i2):
 if i2 and of in ring:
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
 if i2:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def pK(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jh=False,i2=True,gX=
 "huffman",header_mode="primary",ko=0,gY=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 po={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mc(v))if v>1 else 1
 jV=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(jV):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if gY:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,po[block[i]],None
     ))
    i+=1
    continue
   ell,d=jI(block,i,window,max_len,overlap,jh)
   gL=ell<min_match
   if lazy and not gL and i+1<len(block):
    o7,_dn=jI(block,i+1,window,max_len,overlap,jh)
    if o7>=ell+1:
     gL=True
   if gL:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,po[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=lX(d,ring,i2);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 dx=[0]*len(jV)
 for item in raw:
  dx[item[0]]+=1
 g2=[];er=[];block_headers=[]
 for bi in range(len(jV)):
  items=[r for r in raw if r[0]==bi];nj=Counter(r[9]for r in items)
  pw=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=gT(nj);ll,_,_=gT(pw)
  g2.append(ml);er.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nj)+4*len(pw))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ka=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 eu=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and gX=="fixed":
   ni=width_v
  else:
   ni=g2[bi][sym]
  iN=er[bi][ls]if ls is not None else 0
  kn=extra+(ko if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=ni;split["length_tree"]+=iN
  split["extra_offset"]+=kn;h6=ni+iN+kn
  element_bases.append(h6)
  gS=(block_headers[bi]/dx[bi]if dx[
   bi]else 0.0)
  charge=h6+gS
  if kind=="literal":
   allocated[start]+=charge;gF=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   gF=seq[start:start+ell]
  eu[bi]+=h6;ka+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),ka if ka!=int(
   ka)else int(ka)))
  for x in set(gF):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(jV):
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
     if i2:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if i2:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),dx[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),eu[bi])for bi in range(len(
  jV)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(jV),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in g2),"length_distinct":sum(
  len(x)for x in er),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bE(r7):
 bits=bin(r7+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def jW(seq,block_size=4096,sl=True,sm=True,sn=True
 ,ex=False,group_size=50,header_mode="primary",iA=
 False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq))
 jV=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];rI=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];gR=0;ka=0.0;decoded=[];ok=True
 for bi,block in enumerate(jV):
  base=bi*block_size;eh=f6(set(block));sent=i9(block)
  if ex:
   alphabet=[sent]+eh
  else:
   alphabet=eh+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sl:
   ext=block+[sent];order=bN([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   il=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   il=[base+j for j in range(len(block))]
  if sm:
   mtf=lc(last,alphabet)
  else:
   mtf=[]
  rI.extend(mtf)
  dj=([ln for val,ln in r8(mtf)if val==0]if sm
   else[])
  zero_runs.extend(dj);coded=[]
  if sm:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sn:
     r7=1
     while j+r7<len(mtf)and mtf[j+r7]==0:
      r7+=1
     cover=tuple(range(j,j+r7))
     for sym in bE(r7):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=r7
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;ii=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;ii=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if iA:
   width=max(1,mc(ii))if ii>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    ii)}
   lC=0
  else:
   lengths=bm(freq,list(range(ii)),20);lC=5
   p7=lengths[0]
   for sym in range(ii):
    lC+=1+2*abs(lengths[sym]-p7);p7=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(ii))
  groups= -(-len(coded)//group_size);gR+=groups;fz=3+15+groups
  iI=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  j6=sum(lengths[sym]for sym,_k,_c in coded)
  pZ=(iI+fz+lC);block_headers.append(iI)
  block_overheads.append(pZ);split["block_header"]+=iI
  split["selector"]+=fz;split["table_header"]+=lC
  split["coded"]+=j6
  per_block.append((bi,len(block),a_size,primary_index,len(
   dj),len(coded),groups,pZ+j6))
  spread=(pZ+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+pZ/len(coded);ka+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),ka if ka!=int(ka)else
    int(ka)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);nI=set()
   for j in cover:
    pos=il[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;nI.add(seq[pos])
   for x in nI:
    covering_counts[x]+=1
  if sm:
   for j,v in enumerate(mtf):
    if v==0 and il[j]is not None:
     covered_counts[seq[il[j]]]+=1
  sh=[sym for sym,_k,_c in coded]
  if iA:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sh)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=jz(lengths,list(range(ii)))
   bitstr="".join(codes[sym]for sym in sh)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sh or consumed!=j6:
   ok=False
  if sm:
   rJ=[];rR=[]
   for sym in got:
    if sym==eob:
     break
    if sn and sym in(0,1):
     rR.append(sym)
     continue
    if rR:
     r7=sum((d+1)*(1<<k)for k,d in enumerate(rR))
     rJ.extend([0]*r7);rR=[]
    rJ.append(0 if sym==0 else sym-1)
   if rR:
    r7=sum((d+1)*(1<<k)for k,d in enumerate(rR))
    rJ.extend([0]*r7)
   lst=list(alphabet);pt=[]
   for idx in rJ:
    x=lst[idx];pt.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   pt=[alphabet[sym]for sym in got if sym!=eob]
  if sl:
   starts={}
   for pos,x in enumerate(sorted(pt,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in pt:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   mj=[];idx=primary_index
   for _ in range(len(pt)):
    mj.append(pt[idx]);idx=lf[idx]
   r0=mj[::-1];l9=r0[:-1]
   if r0!=ext:
    ok=False
  else:
   l9=pt
  if l9!=block:
   ok=False
  decoded.extend(l9)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(jV),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":rI,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":gR,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dh(value):
 return 8*(-(-max(1,value.bit_length())//7))
def sx(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jh=False,qc=4,cF=
 False,cg=True,j1="choice",container_mode=
 "primary",fo=2):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 wlit=max(1,mc(v))if v else 0
 j3=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;ka=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(j3):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=jI(chunk,i,window,max_len,overlap,jh)
   gL=ell<min_match
   if lazy and not gL and i+1<m:
    o7,_dn=jI(chunk,i+1,window,max_len,overlap,jh)
    if o7>=ell+1:
     gL=True
   if gL:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];lE=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=fo+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pv=mc(ell)
    if qc>0 and arg in ring:
     slot=ring.index(arg);charge=4+pv;tkind="rep_match"
    else:
     slot= -1;charge=20+pv;tkind="explicit_match"
    if qc>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qc:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lE+=charge
  props=8 if(cg or ci==0)else 0;iR=40+props
  g1=lE+32;fH=24;eE=m*wlit
  if j1=="uncompressed":
   choice="uncompressed"
  elif j1=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if iR+g1<=fH+
    eE else"uncompressed")
  if cF or ci==0:
   reset="dict+state+props"
  elif cg:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   iI=iR;hd=g1
  else:
   iI=fH;hd=eE;reset="uncompressed"
  chunk_headers+=iI;chunk_payloads+=hd
  sb=(fH+eE-iI-hd)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iI,hd,sb))
  counts[choice+"_chunk"]+=1;spread=iI/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kf=32/m
   for t in range(m):
    allocated[base+t]+=kf
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;ka+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ka))
    element_bases.append(charge);gF=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(gF):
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
   ka+=hd
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hd,ka))
   element_bases.append(hd)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 jZ=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+jZ)//8
  )
 varints=(dh(1),dh(unpadded),dh(n)
  )
 mV=8+sum(varints);kL=mV+(-mV)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":jZ,"index":kL,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(j3),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dI=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
cP=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
cO=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
ck=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def ct(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(dI)-1):
  if dI[idx]<=ml<dI[idx+1]:
   return(257+idx,dI[idx],cP[idx])
 return 285,258,0
def bS(of):
 of=min(max(of,1),32768)
 for idx in range(len(cO)-1):
  if cO[idx]<=of<cO[idx+1]:
   return(idx,cO[idx],ck[idx])
 return(29,cO[29],ck[29])
def lV(lengths):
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
def mO(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jh=False,jU="dynamic",container_mode="primary",
 iT=None,cb=0):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 wlit=max(1,mc(v))if v else 0
 if iT:
  chunks=[seq[i:i+iT]for i in range(0,n,iT)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ka=0;decoded=[];ok=True;pd=tuple(0 for _ in range(286))
 ku=tuple(0 for _ in range(30));pb=tuple(0 for _ in range(19))
 mJ=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iT if iT else 0);m=len(chunk)
  ek=f6(set(chunk))
  sym_of={x:i for i,x in enumerate(ek)};raw=[]
  if jU=="stored":
   raw=[]
  elif jU=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jI(chunk,i,window,max_len,overlap,jh);emit=ell<min_match
    if lazy and not emit and i+1<m:
     o7,_dn=jI(chunk,i+1,window,max_len,overlap,jh
      )
     if o7>=ell+1:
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
    ll_freq[ct(ell)[0]]+=1;dist_freq[bS(arg)[0]]+=1
  if jU!="stored":
   ll_freq[256]+=1
  if jU in("dynamic","static"):
   gZ=bm(ll_freq,list(range(286)),15)
   em=bm(dist_freq,list(range(30)),15)
  elif jU=="fixed":
   gZ={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   em={x:5 for x in range(30)}
  else:
   gZ={x:0 for x in range(286)};em={x:0 for x in range(30)}
  ry=[gZ[x]for x in range(286)]
  mr=[em[x]for x in range(30)]
  if jU in("dynamic","static"):
   rle=lV(ry+mr);qZ=Counter(sym for sym,_t,_e in rle)
   gz=bm(qZ,list(range(19)),7)
   table=sum(gz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jU=="fixed":
   rle=[];gz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pd=tuple(ry);ku=tuple(mr)
   pb=tuple(gz[x]for x in range(19));mJ=list(rle)
  lE=0;la=0;g3=0
  if jU=="stored":
   lE=m*wlit;ka+=lE
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lE,
    ka))
   element_bases.append(lE)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=gZ[sym_of[arg]];la+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ct(ell);dsym,_db,dextra=bS(arg)
     charge=(gZ[lsym]+lextra+em[dsym]+dextra);g3+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gF=chunk[start:start+ell]
     for x in set(gF):
      covering_counts[x]+=1
     for x in gF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lE+=charge;ka+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ka))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  o9=(0 if jU=="stored"else gZ[256])
  if jU!="stored":
   ka+=o9
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,o9,
    ka))
   element_bases.append(o9);counts["eob"]+=1
  if jU=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lE+o9))%8
  gzip_header=80+cb;trailer=64;fD=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fD=0
  g4=(gzip_header+block_header+fD+lE+
   o9+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=fD;split["tokens"]+=lE;split["eob"]+=o9
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,la+g3,la,g3
   ,gzip_header,block_header,fD,lE,o9,padding,
   trailer,g4))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pd
  ,"dist_lengths":ku,"cl_lengths":pb,"rle":mJ,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oa(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jh=False,jU="dynamic",container_mode="primary",
 iT=None,cb=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 wlit=max(1,mc(v))if v else 0
 if iT:
  chunks=[seq[i:i+iT]for i in range(0,n,iT)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ka=0;decoded=[];ok=True;pd=tuple(0 for _ in range(286))
 ku=tuple(0 for _ in range(30));pb=tuple(0 for _ in range(19))
 mJ=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iT if iT else 0);m=len(chunk)
  ek=f6(set(chunk))
  sym_of={x:i for i,x in enumerate(ek)};raw=[]
  if jU=="stored":
   raw=[]
  elif jU=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jI(chunk,i,window,max_len,overlap,jh);emit=ell<min_match
    if lazy and not emit and i+1<m:
     o7,_dn=jI(chunk,i+1,window,max_len,overlap,jh
      )
     if o7>=ell+1:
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
    ll_freq[ct(ell)[0]]+=1;dist_freq[bS(arg)[0]]+=1
  if jU!="stored":
   ll_freq[256]+=1
  if jU in("dynamic","static"):
   gZ=bm(ll_freq,list(range(286)),15)
   em=bm(dist_freq,list(range(30)),15)
  elif jU=="fixed":
   gZ={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   em={x:5 for x in range(30)}
  else:
   gZ={x:0 for x in range(286)};em={x:0 for x in range(30)}
  ry=[gZ[x]for x in range(286)]
  mr=[em[x]for x in range(30)]
  if jU in("dynamic","static"):
   rle=lV(ry+mr);qZ=Counter(sym for sym,_t,_e in rle)
   gz=bm(qZ,list(range(19)),7)
   table=sum(gz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jU=="fixed":
   rle=[];gz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pd=tuple(ry);ku=tuple(mr)
   pb=tuple(gz[x]for x in range(19));mJ=list(rle)
  lE=0;la=0;g3=0
  if jU=="stored":
   lE=m*wlit;ka+=lE
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lE,
    ka))
   element_bases.append(lE)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=gZ[sym_of[arg]];la+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ct(ell);dsym,_db,dextra=bS(arg)
     charge=(gZ[lsym]+lextra+em[dsym]+dextra);g3+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gF=chunk[start:start+ell]
     for x in set(gF):
      covering_counts[x]+=1
     for x in gF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lE+=charge;ka+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ka))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  o9=(0 if jU=="stored"else gZ[256])
  if jU!="stored":
   ka+=o9
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,o9,
    ka))
   element_bases.append(o9);counts["eob"]+=1
  if jU=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lE+o9))%8
  zlib_header=16+cb;trailer=32;fD=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   fD=0
  g4=(zlib_header+block_header+fD+lE+
   o9+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=fD;split["tokens"]+=lE;split["eob"]+=o9
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,la+g3,la,g3
   ,zlib_header,block_header,fD,lE,o9,padding,
   trailer,g4))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pd
  ,"dist_lengths":ku,"cl_lengths":pb,"rle":mJ,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def qK(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jh=False,jU="dynamic",container_mode="primary",
 iT=None,cb=0):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 wlit=max(1,mc(v))if v else 0
 if iT:
  chunks=[seq[i:i+iT]for i in range(0,n,iT)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 ka=0;decoded=[];ok=True;pd=tuple(0 for _ in range(286))
 ku=tuple(0 for _ in range(30));pb=tuple(0 for _ in range(19))
 mJ=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*iT if iT else 0);m=len(chunk)
  ek=f6(set(chunk))
  sym_of={x:i for i,x in enumerate(ek)};raw=[]
  if jU=="stored":
   raw=[]
  elif jU=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=jI(chunk,i,window,max_len,overlap,jh);emit=ell<min_match
    if lazy and not emit and i+1<m:
     o7,_dn=jI(chunk,i+1,window,max_len,overlap,jh
      )
     if o7>=ell+1:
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
    ll_freq[ct(ell)[0]]+=1;dist_freq[bS(arg)[0]]+=1
  if jU!="stored":
   ll_freq[256]+=1
  if jU in("dynamic","static"):
   gZ=bm(ll_freq,list(range(286)),15)
   em=bm(dist_freq,list(range(30)),15)
  elif jU=="fixed":
   gZ={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   em={x:5 for x in range(30)}
  else:
   gZ={x:0 for x in range(286)};em={x:0 for x in range(30)}
  ry=[gZ[x]for x in range(286)]
  mr=[em[x]for x in range(30)]
  if jU in("dynamic","static"):
   rle=lV(ry+mr);qZ=Counter(sym for sym,_t,_e in rle)
   gz=bm(qZ,list(range(19)),7)
   table=sum(gz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif jU=="fixed":
   rle=[];gz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];gz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pd=tuple(ry);ku=tuple(mr)
   pb=tuple(gz[x]for x in range(19));mJ=list(rle)
  lE=0;la=0;g3=0
  if jU=="stored":
   lE=m*wlit;ka+=lE
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,lE,
    ka))
   element_bases.append(lE)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=gZ[sym_of[arg]];la+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ct(ell);dsym,_db,dextra=bS(arg)
     charge=(gZ[lsym]+lextra+em[dsym]+dextra);g3+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     gF=chunk[start:start+ell]
     for x in set(gF):
      covering_counts[x]+=1
     for x in gF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    lE+=charge;ka+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ka))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  o9=(0 if jU=="stored"else gZ[256])
  if jU!="stored":
   ka+=o9
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,o9,
    ka))
   element_bases.append(o9);counts["eob"]+=1
  if jU=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+lE+o9))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cb if mi==0 else 0;fD=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   fD=0
  g4=(local_header+central_directory+eocd+extra+block_header+
   fD+lE+o9+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=fD;split["tokens"]+=lE;split["eob"]+=o9
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,la+g3,la,g3
   ,local_header,block_header,fD,lE,o9,padding,
   central_directory,eocd,extra,g4))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pd
  ,"dist_lengths":ku,"cl_lengths":pb,"rle":mJ,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if jU=="stored"else 8)}
hD=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def hP(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(hD,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def eZ(header):
 return sum(header)
def qy(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kj=None):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if kj:
  chunks=[seq[i:i+kj]for i in range(0,n,kj)]or[[]]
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
 fb=0;iu=0
 if fmt in("pax","longname"):
  fb=1;iu=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 dm=0;e4=0;ej=0;iI=0;dn=0
 ka=0;decoded=[];ok=True;gO=None;kx=0;p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   qv=m*wlit;data_bytes=dict_bytes+(qv+7)//8;data_bits=qv
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  gw=((data_bytes+511)//512)*512 if data_bytes else 0
  ma=gw-data_bytes
  hdr=hP(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   gO=hdr;kx=data_bytes
  iI+=4096;dn+=8*gw;dm+=data_bits
  e4+=byte_pad;ej+=ma;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=gw//512
  nw.append((ei,m,fmt,data_mode,m,4096,8*gw,8*ma+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   ka+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 o8=8*512*end_blocks
 subtotal_bytes=512*fb+(512 if fb else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in nw)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 iZ=8*record_bytes;kn=8*iu;mF=len(chunks)
 split={"header_name":800*mF,"header_rest":3296*mF,
  "extra_entry":kn,"data_bits":dm,"dictionary":8*
  dict_bytes*mF if data_mode=="dictionary"else 0,"byte_padding":
  e4,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in nw)),"end_blocks":o8,"record_padding":
  iZ}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dm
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
 checksum=eZ(gO)if gO else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":mF,
  "chunk_size":kj or 0,"window":blocking,"per_chunk":tuple(
  nw),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dn,"packed_bytes":
  dn//8,"metadata":{"bytes":total_bytes,"pack":mF,
  "unpack":end_blocks,"files":mF+fb,"name_bytes":len(
  name)},"lit_bits":dm,"rep_bits":e4,"exp_bits":
  split["block_padding"],"uncomp_bits":iZ,"files":mF+
  fb,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":kx,
  "data_blocks_bytes":((kx+511)//512)*512 if kx else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
fO=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def fS(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def lT(fmt,kH,pQ):
 total=kH+pQ+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def d0(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def mn(seq,fmt="newc",trailer=True,archive_block=512,no=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kj=None):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if kj:
  chunks=[seq[i:i+kj]for i in range(0,n,kj)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  name=b"x"
 elif no=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 dm=0;e4=0;ka=0;decoded=[];ok=True;p5=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 ky=();kx=0;iy=0;eo=0;subtotal_bytes=0
 def iu(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def l0(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=iu(kind)
  hdr,_vals=fS(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=lT(fmt,len(hdr),len(ename));dpad=d0(fmt,len(edata))
  sj=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sj
  subtotal_bytes+=sj;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  l0(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  hdr,vals=fS(name,data_bytes,fmt=fmt,check=check)
  npad=lT(fmt,len(hdr),len(name));dpad=d0(fmt,data_bytes)
  if ei==0:
   ky=vals;kx=data_bytes;iy=check;eo=dpad
  rC=6 if fmt!="binary"else 2;split["header_magic"]+=8*rC
  split["header_fields"]+=8*(len(hdr)-rC);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  ip=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=ip
  dm+=data_bits;e4+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nw.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 if extra_entry=="hardlink":
  l0("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=fS(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=lT(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  hS=(-subtotal_bytes)%archive_block
 else:
  hS=0
 split["archive_padding"]=8*hS;total=sum(split.values())
 hd=dm
 if container_mode=="data_only":
  total=hd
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
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mF=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mF,"chunk_size":kj or 0,"window":archive_block,
  "per_chunk":tuple(nw),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(kx+eo),
  "packed_bytes":kx+eo,"metadata":{"bytes":
  total_bytes,"pack":mF,"unpack":1 if trailer else 0,"files":
  mF+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dm,"rep_bits":e4,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  mF+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":iy,"check_hex":"%08x"%iy,
  "data_bytes":kx,"data_padded_bytes":kx+eo,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":hS,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":ky,
  "header_hex":tuple("%08x"%x for x in ky),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":nw[0][5]//8 if nw else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jm=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
lR=b"!<arch>\n";dE=b"!<thin>\n"
def jx(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def fQ(data_bytes):
 return data_bytes%2
def qT(seq,fmt="primary",no="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kj=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if kj:
  chunks=[seq[i:i+kj]for i in range(0,n,kj)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="x/"
 elif no=="no_slash":
  member_name="identifiers"
 elif no=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 dm=0;e4=0;ka=0;decoded=[];ok=True;p5=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 ky=();ff=();kx=0;eo=0;kp=()
 fc=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def l3(jg):
  nonlocal kp,fc
  hdr,vals,renders=jx("//",len(jg),mtime=mtime,uid=uid,
   gid=gid)
  dpad=fQ(len(jg));sj=60+len(jg)+dpad
  split["extra_member"]+=8*sj;counts["extra_member"]+=1;kp=vals
  fc=renders
 if fmt=="gnu"or no=="long":
  l3((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=jx("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;kp=vals
  fc=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
   name_field="#1/11";lz=data_bytes+11;split["extra_member"]+=88
   dpad=fQ(lz)
  elif fmt=="gnu"or no=="long":
   name_field="/0";lz=data_bytes;dpad=fQ(data_bytes)
  else:
   name_field=member_name;lz=data_bytes;dpad=fQ(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=jx(name_field,lz,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   ky=vals;ff=renders;kx=data_bytes;eo=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dm+=data_bits
  e4+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  nw.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 total=sum(split.values());hd=0 if fmt=="thin"else dm
 if container_mode=="data_only":
  total=hd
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
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mF=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mF,"chunk_size":kj or 0,"window":68,"per_chunk":tuple(
  nw),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else kx)+
  eo),"packed_bytes":(0 if fmt=="thin"else kx)+
  eo,"metadata":{"bytes":total_bytes,"pack":mF,
  "unpack":extra_n,"files":mF+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dm,"rep_bits":e4,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":mF+
  extra_n,"extra_n":extra_n,"archive_blocks":mF+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":kx,"check_hex":str(
  kx).ljust(10),"data_bytes":kx,"data_padded_bytes":
  kx+eo,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":eo,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":ky,
  "header_hex":ff,"trailer_vals":kp,"trailer_hex":
  fc,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dM=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
cQ=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def lZ(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def f5(value):
 return len(lZ(value))
def jM(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def jL(fields):
 size=len(fields);body=lZ(size)+fields;crc=jM(body)
 return crc.to_bytes(4,"little")+body,crc,size
def db(solid=False):
 fields=(lZ(1)+lZ(0)+lZ(1 if solid else 0))
 return jL(fields)
def d9():
 fields=(lZ(5)+lZ(0)+lZ(0))
 return jL(fields)
def da(name,data_bytes,qD=None):
 if qD is None:
  qD=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,qD,32,0,2,len(name_b))
 fields=b"".join(lZ(x)for x in vals)+name_b;block,crc,size=jL(fields)
 renders=tuple(tuple(lZ(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",f5(size)),("type",1),(
  "header_flags",1),("data_size",f5(data_bytes)),("file_flags",
  1),("unpacked_size",f5(qD)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",f5(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def p9(seq,rar4=False,solid=False,extra_block=None,no=
 "primary",container_mode="primary",data_mode="wlit",kj=None,
 fC=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if kj or fC:
  size=kj or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="x"
 elif no=="long":
  member_name="a"*101
 elif no=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 dm=0;e4=0;ka=0;decoded=[];ok=True;p5=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 iw={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*iw[extra_block];counts["extra_member"]+=1
 first={};ss=len(chunks)if fC else 1;nM=7 if rar4 else 8
 k4=13 if rar4 else 8;split["signature"]+=8*nM*ss
 split["main_header"]+=8*k4*ss;split["end_header"]+=64*ss
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  directory=no=="directory";stored=0 if directory else data_bytes
  qD=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=da(member_name,stored,
   qD)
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
  dm+=data_bits;e4+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nw.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 total=sum(split.values())
 hd=0 if no=="directory"else dm
 if container_mode=="data_only":
  total=hd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  mv=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in mv)
  for k in mv:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);mF=len(chunks);total_bytes=total//8
 main_block,main_crc,k6=db(solid)
 mD,rg,mE=d9()
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  mF,"chunk_size":(kj or 4096)if(kj or
  fC)else 0,"window":51,"per_chunk":tuple(nw),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":mF,"unpack":extra_n,
  "files":mF+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dm,"rep_bits":e4,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":mF+extra_n,"extra_n"
  :extra_n,"archive_blocks":mF+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  lZ(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+mF+extra_n+(2*(ss-1)if fC else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,k6,rg,mE),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,mE,rg),
  "trailer_hex":tuple(tuple(lZ(x))for x in(5,0,0)),"magic":
  cQ if rar4 else dM,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
dF=tuple(b"MSCF")
def ow(value):
 return int(value).to_bytes(2,"little")
def ox(value):
 return int(value).to_bytes(4,"little")
def oP(seq,fG=0,reserved_area=False,ny=False,
 set_id=0,mU=0,no="primary",container_mode="primary",
 data_mode="wlit",kj=None,iB=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj or iB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="x"
 elif no=="long":
  member_name="a"*101
 elif no=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=no=="directory";files=len(chunks)
 folders=files if iB else 1
 iu=12 if reserved_area else 24 if ny else 0
 extra_n=1 if reserved_area else 2 if ny else 0
 flags=0x0004 if reserved_area else 0x0003 if ny else 0
 coff_files=36+iu+8*folders;gy=16+len(member_name)+1
 data_start=coff_files+gy*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nw=[];j2=[];dm=0
 e4=0;ka=0;decoded=[];ok=True;p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dm+=data_bits;e4+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nw.append((ei,m,"cab",data_mode,m,8*gy,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 total_blocks=sum(r["blocks"]for r in j2)
 hp=sum(r["stored"]for r in j2)
 total_bytes=data_start+hp+8*total_blocks;folder_starts=[]
 cursor=data_start
 if iB:
  for row in j2:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 by=[r["blocks"]for r in j2]if iB else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if ny else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dm,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":e4}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hd=0 if directory else dm
 if container_mode=="data_only":
  total=hd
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
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0]
 iz=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,mU,folder_starts[0],total_blocks,fG,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(ox(total_bytes)),tuple(ox(
  coff_files)),tuple(ox(folder_starts[0])),tuple(ow(
  total_blocks)),tuple(ow(fG)),tuple(ox(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(nw)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(ox(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hp,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,iz,iz,first["blocks"]),
  "trailer_hex":(tuple(ox(0)),tuple(ow(iz)),tuple(
  ow(iz))),"magic":dF,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":gy,
  "trailer_padded":8,"member_name":member_name,"end_magic":(fG
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  by),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
qN=(0x60,0xEA)
def ou(value):
 return int(value).to_bytes(2,"little")
def ov(value):
 return int(value).to_bytes(4,"little")
def ot(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def oJ(seq,method=0,mK=None,extended=False,di=0
 ,file_comment=0,no="primary",container_mode="primary",data_mode=
 "wlit",kj=None):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="x"
 elif no=="long":
  member_name="a"*101
 elif no=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gi="identifiers.arj";directory=no=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);k5={"volume":0x04,"chapter":0x08}.get(mK,0)
 file_flags=0x01 if mK=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if di else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gi)+1+di+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nw=[];j2=[];dm=0
 e4=0;ka=0;decoded=[];ok=True;p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dm+=data_bits;e4+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nw.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 hp=sum(r["stored"]for r in j2)
 total_bytes=main_block+files*file_block+hp+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gi),"main_name_nul":8
  ,"main_comment":8*di,"main_comment_nul":8,"main_crc":32,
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
  directory else dm,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":e4,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hd=0 if directory else dm
 if container_mode=="data_only":
  total=hd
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
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0];archive_blocks=files+2
 k3=(ou(0xEA60)+ou(30)+bytes([30,11,1,2,k5,0,
  2,0])+ov(0)+ov(0)+ov(total_bytes)+ov(0)+
  ou(0)+ou(0)+bytes([0,0]))
 assert len(k3)==34
 main_crc=ot(k3+gi.encode()+b"\x00"+b"c"*
  di+b"\x00")
 kr=(ou(0xEA60)+ou(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+ov(0)+ov(first["stored"])+
  ov(first["stored"])+ov(ot(first["payload"]))+ou
  (0)+ou(0x20)+ou(0))
 assert len(kr)==34
 file_crc=ot(kr+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,k5,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  ot(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(k3),tuple(gi.encode()),(0,),tuple(
  ov(main_crc)),tuple(kr),tuple(member_name.encode()),(0,),
  tuple(ov(file_crc)),tuple(ou(0xEA60)+ou(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(nw),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(ov(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hp,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,k5,file_flags),"trailer_hex":(
  tuple(ou(0xEA60)),tuple(ou(0)),tuple(ov(main_crc))),
  "magic":qN,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,k5,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
hC="-lh0-"
def oB(value):
 return int(value).to_bytes(2,"little")
def oC(value):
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
def eR(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def px(seq,method="-lh0-",level=1,fa=None,no=
 "primary",container_mode="primary",data_mode="wlit",kj=None):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="x"
 elif no=="long":
  member_name="a"*101
 elif no=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=no=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=eR(fa)
 extra_n=1 if fa else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 ce=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 j2=[];dm=0;e4=0;ka=0;decoded=[];ok=True
 p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dm+=data_bits;e4+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nw.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 hp=sum(r["stored"]for r in j2)
 total_bytes=files*header_block+hp+1;ro=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*ro*files,"os_id":8*ro*files,"extended_size":16*ro*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dm,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":e4,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hd=0 if directory else dm
 if container_mode=="data_only":
  total=hd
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
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0];archive_blocks=files+1
 crc16=jH(first["payload"])
 body=(method.encode()+oC(first["stored"])+oC(first["stored"]
  )+oC(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(oB(crc16)+b"U"+oB(len(extended_data)))
 assert len(body)==ce;checksum=sum(body)%256
 lz=(oB(ce)if level==2 else bytes([
  ce]))
 header_bytes=(lz+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(ce,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(lz),(checksum,),tuple(method.encode()),tuple(
  oC(first["stored"])),tuple(member_name.encode()),tuple(oB(
  crc16)),(0x55,)if level else(),tuple(oB(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(nw),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hp,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  oB(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
hy=2;hx=0x1A
def oq(value):
 return int(value).to_bytes(2,"little")
def os(value):
 return int(value).to_bytes(4,"little")
def jy(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def oI(seq,method=2,no="primary",container_mode="primary",
 data_mode="wlit",kj=None):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="x"
 elif no=="long13":
  member_name="a"*13
 elif no=="truncated":
  member_name=("a"*101)[:13]
 elif no=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kq=member_name[:13];rN=13-len(kq)
 directory=no=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nw=[];j2=[];dm=0
 e4=0;ka=0;decoded=[];ok=True;p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dm+=data_bits;e4+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nw.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 hp=sum(r["stored"]for r in j2)
 total_bytes=files*header_block+hp+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kq)*
  files,"nul_padding":8*rN*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dm,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":e4,
  "end_marker":16}
 total=sum(split.values());hd=0 if directory else dm
 if container_mode=="data_only":
  total=hd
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
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0];archive_blocks=files+1
 crc16=jy(first["payload"]);field=kq.encode()+bytes(rN)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+os(first["stored"])+
  oq(0x0021)+oq(0)+oq(crc16)+os(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kq,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kq),rN,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(os(first["stored"
  ])),tuple(oq(0x0021)),tuple(oq(crc16)),tuple(os(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(nw),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hp,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,rN,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(oq(crc16))),"magic":(
  0x1A,method),"namesize":len(kq),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kq),rN),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
hE=0;on=0xFDC4A7DC
def oF(value):
 return int(value).to_bytes(2,"little")
def oG(value):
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
def jQ(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qL(seq,method=0,no="primary",container_mode="primary",
 data_mode="wlit",kj=None,di=0,e8=0,
 sr=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="x"
 elif no=="long13":
  member_name="a"*13
 elif no=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kq=member_name[:13];rN=13-len(kq);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if di else 0)+(1 if e8 else 0)+(1 if
  sr else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();nw=[];j2=[];dm=0
 e4=0;ka=0;decoded=[];ok=True;p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dm+=data_bits;e4+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  nw.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 hp=sum(r["stored"]for r in j2)
 iu=di+files*(e8+sr)
 total_bytes=archive_block_bytes+di+files*header_block+iu\
  -di+hp
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kq)*files,
  "nul_padding":8*rN*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  iu,"data_bits":0 if directory else dm,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":e4}
 total=sum(split.values());hd=0 if directory else dm
 gh=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 ki=tuple(k for k in split if k not in gh and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gh)
  for k in gh:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in ki)
  for k in ki:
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
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0];archive_blocks=files+1
 crc16=jP(first["payload"]);field=kq.encode()+bytes(rN)
 assert len(field)==13;first_offset=archive_block_bytes+di;offsets=[]
 pos=first_offset
 for r in j2:
  offsets.append(pos);pos+=header_block+sr+e8+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=jP(first["payload"])
 crc32=jQ(first["payload"])
 bv=archive_block_bytes if di else 0
 b8=(offsets[0]+header_block+sr if e8 else
  0)
 next_offset=offsets[1]if files>1 else 0
 e3=(oG(on)+oG(first_offset)+oG(0)+
  bytes([2,10])+oG(bv)+oF(di)+
  bytes(12)+bytes(2))
 assert len(e3)==34
 ip=(oG(on)+oG(next_offset)+oG(offsets[0
  ])+oF(0x0021)+oF(0)+oF(crc16)+oG(first["stored"
  ])+oG(first["stored"])+bytes([2,10,deleted,0])+oG(
  b8)+oF(e8)+field+bytes([sr,0])+
  oG(crc32)+bytes(1))
 assert len(ip)==header_block;header_bytes=e3+ip
 checksum=crc16
 header_vals=(on,first_offset,0,2,10,bv,
  di,12,on,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,b8,
  e8,kq,sr,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kq),rN,13,method)
 header_hex=(tuple(oG(on)),tuple(oG(first_offset)),
  tuple(oG(0)),(2,),(10,),tuple(oG(bv)),
  tuple(oF(di)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (oG(on)),tuple(oG(next_offset)),tuple(oG(
  offsets[0])),tuple(oF(0x0021)),tuple(oF(0)),tuple(oF(
  crc16)),tuple(oG(first["stored"])),tuple(oG(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(oG(b8)),tuple(
  oF(e8)),tuple(field),(sr,),(0,),tuple(oG(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(nw),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hp,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,rN,files)
  ,"trailer_hex":((0,),tuple(field),tuple(oF(crc16))),"magic":(
  on,),"namesize":len(kq),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kq),rN),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jr=b"PACK"
def oD(value):
 return int(value).to_bytes(4,"little")
def p3(seq,no="primary",container_mode="primary",data_mode=
 "wlit",kj=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="x"
 elif no=="long56":
  member_name="a"*56
 elif no=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kq=member_name[:56];rN=56-len(kq);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 j2=[];dm=0;e4=0;ka=0;decoded=[];ok=True
 p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dm+=data_bits;e4+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nw.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 hp=sum(r["stored"]for r in j2);iu=0
 total_bytes=archive_block_bytes+hp+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kq)*files,"nul_padding":8*rN*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dm,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":e4}
 total=sum(split.values());hd=dm
 gh=("magic","directory_offset","directory_length")
 ki=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gh)
  for k in gh:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ki)
  for k in ki:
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
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0];archive_blocks=files+1
 field=kq.encode()+bytes(rN);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in j2:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in j2:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 e3=(jr+oD(dir_offset)+oD(dir_length))
 assert len(e3)==12
 ip=(field+oD(offsets[0])+oD(first["stored"]))
 assert len(ip)==header_block;header_bytes=e3+ip
 header_vals=("PACK",dir_offset,dir_length,kq,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kq),rN,56,0,layout,data_mode)
 header_hex=(tuple(jr),tuple(oD(dir_offset)),tuple(oD
  (dir_length)),tuple(field),tuple(oD(offsets[0])),tuple(oD(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(nw),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hp,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rN,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kq),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kq),rN),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
ju=b"PWAD"
def oE(value):
 return int(value).to_bytes(4,"little")
def qF(seq,no="primary",k2="primary",container_mode=
 "primary",data_mode="wlit",kj=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="X"
 elif no=="lower":
  member_name="identifi"
 elif no=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kq=member_name[:8];rN=8-len(kq)
 magic=b"IWAD"if k2=="iwad"else ju;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 j2=[];dm=0;e4=0;ka=0;decoded=[];ok=True
 p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dm+=data_bits;e4+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nw.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 hp=sum(r["stored"]for r in j2);iu=0
 total_bytes=archive_block_bytes+hp+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kq)*files,"nul_padding":8*
  rN*files,"extra_entry":0,"data_bits":dm,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  e4}
 total=sum(split.values());hd=dm
 gh=("magic","numlumps","infotableofs")
 ki=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gh)
  for k in gh:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ki)
  for k in ki:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0];archive_blocks=files+1
 field=kq.encode()+bytes(rN);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in j2:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in j2:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 e3=(magic+oE(files)+oE(dir_offset))
 assert len(e3)==12
 ip=(oE(offsets[0])+oE(first["stored"])+field)
 assert len(ip)==header_block;header_bytes=e3+ip
 header_vals=(magic.decode(),files,dir_offset,kq,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kq),rN,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(oE(files)),tuple(oE(
  dir_offset)),tuple(oE(offsets[0])),tuple(oE(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(nw),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hp,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rN,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kq),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kq),rN),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dH=b"KenSilverman"
def oy(value):
 return int(value).to_bytes(4,"little")
def pj(seq,no="primary",qr="primary",container_mode=
 "primary",data_mode="wlit",kj=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="X.DAT"
 elif no=="lower":
  member_name="identifi.dat"
 elif no=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kq=member_name[:12];rN=12-len(kq)
 signature=b"kensilverman"if qr=="lower_sig"else dH;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 j2=[];dm=0;e4=0;ka=0;decoded=[];ok=True
 p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dm+=data_bits;e4+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nw.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 hp=sum(r["stored"]for r in j2);iu=0
 total_bytes=archive_block_bytes+hp+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kq)*files
  ,"nul_padding":8*rN*files,"size":32*files,"extra_entry":0,
  "data_bits":dm,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":e4}
 total=sum(split.values());hd=dm
 gh=("signature","numfiles");ki=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gh)
  for k in gh:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ki)
  for k in ki:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0];archive_blocks=files+1
 field=kq.encode()+bytes(rN);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in j2:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in j2:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 e3=(signature+oy(files));assert len(e3)==16
 ip=(field+oy(first["stored"]));assert len(ip)==header_block
 header_bytes=e3+ip
 header_vals=(signature.decode(),files,dir_offset,kq,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kq),rN,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oy(files)),tuple(oy(
  dir_offset)),tuple(field),tuple(oy(first["stored"])),tuple(
  oy(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(nw),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hp,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rN,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kq),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kq),rN),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
dJ=b"DHF"
def oz(value):
 return int(value).to_bytes(4,"little")
def pm(seq,no="primary",qr="primary",container_mode=
 "primary",data_mode="wlit",kj=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 size=kj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if no=="short":
  member_name="X.DAT"
 elif no=="lower":
  member_name="identifiers.d"
 elif no=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kq=member_name[:13];rN=13-len(kq)
 signature=b"dhf"if qr=="lower_sig"else dJ;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();nw=[]
 j2=[];dm=0;e4=0;ka=0;decoded=[];ok=True
 p5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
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
  j2.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dm+=data_bits;e4+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  nw.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
   elements.append((len(elements)+1,ei,"literal",p5+t+1,1,(x,index[
    x]),charge,ka))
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
  p5+=m
 hp=sum(r["stored"]for r in j2);iu=0
 total_bytes=archive_block_bytes+hp+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kq)*files
  ,"nul_padding":8*rN*files,"size":32*files,"extra_entry":0,
  "data_bits":dm,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":e4}
 total=sum(split.values());hd=dm
 gh=("signature","numfiles");ki=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gh)
  for k in gh:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in ki)
  for k in ki:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=j2[0];archive_blocks=files+1
 field=kq.encode()+bytes(rN);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in j2:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in j2:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 e3=(signature+oz(files));assert len(e3)==7
 ip=(field+oz(first["stored"]));assert len(ip)==header_block
 header_bytes=e3+ip
 header_vals=(signature.decode(),files,dir_offset,kq,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kq),rN,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(oz(files)),tuple(oz(
  dir_offset)),tuple(field),tuple(oz(first["stored"])),tuple(
  oz(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(nw),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hp,"packed_bytes":hp,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dm,"rep_bits":
  e4,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hp,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,rN,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kq),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kq),rN),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
hB=b"(This file must be converted with BinHex 4.0)"
eI=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(eI)==64;assert len(hB)==45
def jD(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def cY(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def fX(data):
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
def jE(data,ql):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif ql and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pn(seq,hU="primary",line_mode="lf",wrap=64,no=
 "primary",nX="primary",fy="empty",qk="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if no=="short":
  member_name="X.DAT"
 elif no=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 nW="BINA"if nX=="bina_muse"else"TEXT"
 q3="MUSE"if nX=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qe=payload if fy=="copy"else b"";name_bytes=member_name.encode()
 kI=(bytes([len(name_bytes)])+name_bytes+bytes([0])+nW.
  encode()+q3.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qe).to_bytes(4,"big"))
 kE=jD(kI);o0=jD(payload)
 hh=jD(qe);header=kI+kE.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+o0.to_bytes(2,"big")+qe+hh.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=kI+payload+qe
 else:
  binary=(header+payload+o0.to_bytes(2,"big")+qe+hh
   .to_bytes(2,"big"))
 gs=len(binary)
 if qk=="run":
  rle,escaped=fX(binary)
 else:
  rle,escaped=cY(binary)
 nH=len(rle);encoded_chars=(8*nH+5)//6
 p2=encoded_chars*6-8*nH
 acc=int.from_bytes(rle,"big")<<p2 if nH else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(eI[(acc>>shift)&63])
 rf="".join(chars).encode();assert len(rf)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rf[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 kQ=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=hB
 if hU in("no_banner","banner_excluded"):
  hV=b"";hT=0;eg=0
 elif hU=="banner_no_lf":
  hV=banner;hT=8*len(banner);eg=0
 else:
  hV=banner+eol;hT=8*len(banner);eg=8*len(eol)
 if hU=="colons_lfs_excluded":
  text=banner+rf
  split={"banner":hT,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(hV+b":"+body+b":"+eol)
  split={"banner":hT,"banner_lf":eg,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*kQ,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if hU not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if hU=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif hU=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if hU!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rf:
   ok=False
  rev={c:i for i,c in enumerate(eI)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if p2 and value&((1<<p2)-1):
   ok=False
  qj=(value>>p2).to_bytes(nH,"big")if nH else b""
  if qj!=rle:
   ok=False
  h7=jE(qj,qk=="run")
  if h7!=binary:
   ok=False
  if container_mode=="no_header":
   fork=h7[:data_bytes]if h7 else b""
   rest=h7[data_bytes:]if h7 else b""
   if len(rest)!=4+len(qe):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=o0:
    ok=False
   elif rest[2:2+len(qe)]!=qe:
    ok=False
   elif int.from_bytes(rest[2+len(qe):],"big")!=hh:
    ok=False
  elif container_mode=="no_crcs":
   fork=h7[len(kI):len(kI)+data_bytes]if h7 else b""
   if h7[:len(kI)]!=kI:
    ok=False
  else:
   if h7[:len(header)]!=header:
    ok=False
   fork=h7[len(header):len(header)+data_bytes]if h7 else b""
   tail=h7[len(header)+data_bytes:]if h7 else b""
   if len(tail)!=4+len(qe):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=o0:
    ok=False
   elif tail[2:2+len(qe)]!=qe:
    ok=False
   elif int.from_bytes(tail[2+len(qe):],"big")!=hh:
    ok=False
   if jD(kI)!=kE:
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
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(hB.decode(),member_name,0,nW,q3,0,
  data_bytes,len(qe),kE,o0,hh,gs,
  nH,escaped,encoded_chars,kQ,p2,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(nW.encode()),tuple(q3.
  encode()),tuple(kE.to_bytes(2,"big")),tuple(o0.to_bytes(2
  ,"big")),tuple(hh.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qe)),("encoded_chars",encoded_chars),("lines"
  ,kQ))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":nw,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*nH,"packed_bytes":nH,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":iI,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gs,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gs,"archive_pad_bytes":p2,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(kE,o0,
  hh,escaped),"trailer_hex":(tuple(kE.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(hB.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  kQ,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rf}
def b4(data,n8):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if n8=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def b3(chars,n8):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if n8=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qE(seq,nx="644",no="primary",line_mode="lf",
 n8="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if no=="short":
  member_name="X.DAT"
 elif no=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nx;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iK=f"begin {perm} {member_name}";iJ=iK.encode()+eol
 n7=b"`"if n8=="backtick"else b" ";zero_line=n7+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 ld=len(chunks);e7=[];mM=0;space_count=0;kc=[]
 for chunk in chunks:
  enc,pad,spaces=b4(chunk,n8);mM+=pad
  space_count+=spaces;e7.append(enc)
  if container_mode=="length_excluded":
   kc.append(enc)
  else:
   kc.append(bytes([32+len(chunk)])+enc)
 rf=b"".join(e7);encoded_chars=len(rf)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 pR=container_mode in("no_header_end","header_end_excluded")
 kA=b""if pR else iJ;kB=b""if pR else end_line
 body=b"".join(line+eol for line in kc)
 text=kA+body+zero_line+kB
 split={"header":0 if pR else 8*len(iK),"header_lf":0 if
  pR else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*ld,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*ld,"zero_line":8*len(zero_line),
  "end_line":0 if pR else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hc=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=n7:
    length=raw[0]-32;rc=4*((length+2)//3)
    j0=b3(raw[1:1+rc],n8)
    if j0 is None or length<1:
     ok=False
     break
    parts.append(j0[:length]);raw=raw[1+rc:]
   if raw!=n7:
    ok=False
   hc=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=n7:
    ok=False;dl=lines
   else:
    dl=lines[:-1]
   if len(dl)!=ld:
    ok=False
   parts=[]
   for line in dl:
    if container_mode=="length_excluded":
     j0=b3(line,n8)
     if j0 is None:
      ok=False;j0=b""
     parts.append(j0)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     j0=b3(line[1:],n8)
     if j0 is None:
      ok=False;j0=b""
     parts.append(j0[:length])
   hc=b"".join(parts)
   if container_mode=="length_excluded":
    hc=hc[:data_bytes]
  if hc!=payload:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"uue",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,int(perm),n8,chunk_size,
  data_bytes,ld,len(iJ),encoded_chars,mM,byte_pad
  ,len(text),ld,ld,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iK.encode()),tuple(n7),tuple(b"end"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("chunks",
  ld),("encoded_chars",encoded_chars),("length_chars",ld)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nw,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mM,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mM,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mM,"archive_pad_bytes":mM,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ld,encoded_chars,mM,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"crc32":0,
  "archive_block_bytes":len(iJ)+len(zero_line)+len(end_line),
  "dir_offset":len(iJ),"dir_length":ld,"offsets":(len(
  iJ),),"header_bytes":iJ,"uue_text":text,"uue_data":
  payload,"uue_encoded":rf}
fL=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def b6(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jl=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jl+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(fL[group])
 return bytes(out),pad,jl
def b5(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in fL:
    group=fL.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def qH(seq,nx="644",no="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if no=="short":
  member_name="X.DAT"
 elif no=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=nx;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 iK=f"begin {perm} {member_name}";iJ=iK.encode()+eol
 n7=b" "if alphabet_mode=="uue"else b"+";zero_line=n7+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 ld=len(chunks);e7=[];mM=0;zero_count=0;kc=[]
 for chunk in chunks:
  enc,pad,zeros=b6(chunk,alphabet_mode);mM+=pad
  zero_count+=zeros;e7.append(enc)
  if container_mode=="length_excluded":
   kc.append(enc)
  else:
   if alphabet_mode=="uue":
    iO=bytes([32+len(chunk)])
   else:
    iO=fL[len(chunk):len(chunk)+1]
   kc.append(iO+enc)
 rf=b"".join(e7);encoded_chars=len(rf)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 pR=container_mode in("no_header_end","header_end_excluded")
 kA=b""if pR else iJ;kB=b""if pR else end_line
 body=b"".join(line+eol for line in kc)
 text=kA+body+zero_line+kB
 split={"header":0 if pR else 8*len(iK),"header_lf":0 if
  pR else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*ld,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*ld,"zero_line":8*len(zero_line),
  "end_line":0 if pR else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hc=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=n7:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in fL:
     length=fL.index(raw[0])
    else:
     length= -1
    rc=4*((length+2)//3)
    j0=b5(raw[1:1+rc],alphabet_mode)
    if j0 is None or length<1:
     ok=False
     break
    parts.append(j0[:length]);raw=raw[1+rc:]
   if raw!=n7:
    ok=False
   hc=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=n7:
    ok=False;dl=lines
   else:
    dl=lines[:-1]
   if len(dl)!=ld:
    ok=False
   parts=[]
   for line in dl:
    if container_mode=="length_excluded":
     j0=b5(line,alphabet_mode)
     if j0 is None:
      ok=False;j0=b""
     parts.append(j0)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in fL:
      length=fL.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     j0=b5(line[1:],alphabet_mode)
     if j0 is None:
      ok=False;j0=b""
     parts.append(j0[:length])
   hc=b"".join(parts)
   if container_mode=="length_excluded":
    hc=hc[:data_bytes]
  if hc!=payload:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"xxe",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,ld,len(iJ),encoded_chars,mM,byte_pad
  ,len(text),ld,ld,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(iK.encode()),tuple(n7),tuple(b"end"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("chunks",
  ld),("encoded_chars",encoded_chars),("length_chars",ld)
  ,("text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":nw,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*mM,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+mM,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+mM,"archive_pad_bytes":mM,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ld,encoded_chars,mM,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"crc32":0,
  "archive_block_bytes":len(iJ)+len(zero_line)+len(end_line),
  "dir_offset":len(iJ),"dir_length":ld,"offsets":(len(
  iJ),),"header_bytes":iJ,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rf,"xxe_alphabet":fL}
def gg(payload,line_size,ir,container_mode):
 oW={0,10,13,61}
 if ir=="tab":
  oW=oW|{9}
 emitted=bytearray();nZ=0;rj=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;oK=len(emitted)%line_size==0
  kR=(oK and c in(32,46)and ir!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);nZ+=1
  elif c in oW or kR:
   emitted.append(61);emitted.append((c+64)%256);rj+=1
   if kR and c not in oW:
    line_start_escapes+=1
  else:
   emitted.append(c);nZ+=1
 return(bytes(emitted),nZ,rj,line_start_escapes)
def bh(emitted,container_mode):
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
def n5(seq,line_size=128,no="primary",line_mode="crlf",
 ir="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=f6(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mc(v))if v else 0
 if no=="short":
  member_name="X.DAT"
 elif no=="lower":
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
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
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
  iK=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  iK=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 iD=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  iD+=f" pcrc32={crc32:08x}"
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 emitted,nZ,rj,line_start_escapes=gg(payload,
  line_size,ir,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"unescaped_bytes":8*nZ,
  "escape_introducers":8*(rj-line_start_escapes),"escaped_bytes":8*(
  rj-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*nq,"footer":0 if pR else 8
  *len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   if f"size={data_bytes}"not in iK:
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   if f"crc32={crc32:08x}"not in iD:
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;nE=len(emitted)
   while nE>0:
    take=min(line_size,nE);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);nE-=take
   if pos!=len(raw):
    ok=False
   gM=b"".join(parts)
  elif not eol:
   gM=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gM=b"".join(rows)
  if gM!=emitted:
   ok=False
  hc=bh(gM,container_mode)
  if hc is None:
   ok=False;hc=b""
  if hc!=payload:
   ok=False
  if binascii.crc32(hc)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"yenc",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,ir,line_size,
  data_bytes,nq,len(iJ),len(emitted),rj,byte_pad,len
  (text),nZ,nq,len(emitted),len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"=yend"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("emitted_bytes",len(emitted)),("escape_count",rj),(
  "text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rj,"archive_pad_bytes":rj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(emitted),rj,
  line_start_escapes),"trailer_hex":(tuple(iC),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(iJ),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(iJ),
  "main_block":len(iJ),"file_block":len(iJ),"crc32":
  crc32,"archive_block_bytes":len(iJ)+len(iC),
  "dir_offset":len(iJ),"dir_length":nq,"offsets":(len(
  iJ),),"header_bytes":iJ,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oj=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
ol=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def dT(payload,alphabet_mode,ha,container_mode):
 alphabet=ol if alphabet_mode=="urlsafe"else oj;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kb=len(chars);lk=(-kb)%4
 if ha=="none"or container_mode=="padding_excluded":
  ns=0
 else:
  ns=lk
 rf=("".join(chars)+"="*ns).encode()
 return rf,kb,ns
def aU(rf,alphabet_mode):
 alphabet=ol if alphabet_mode=="urlsafe"else oj
 try:
  text=rf.decode("ascii")
 except Exception:
  return None
 qu=text.rstrip("=");ns=len(text)-len(qu)
 if ns>2 or"="in qu:
  return None
 if ns and len(text)%4:
  return None
 if len(qu)%4==1:
  return None
 if any(c not in alphabet for c in qu):
  return None
 padded=qu+"="*((-len(qu))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def h3(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,ns=dT(payload,alphabet_mode,
  ha,container_mode)
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"encoded_data_chars":8*kb,
  "padding_chars":8*ns,"encoded_line_crlfs":8*len(eol)*nq,
  "footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=aU(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"base64",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,len(rf),len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("padding_count",ns),(
  "text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"base64_text":text,"base64_data":payload,"base64_encoded":
  rf}
oh=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oe=("0123456789ABCDEFGHIJKLMNOPQRSTUV");lS={0:0,1:2,2:4,3:5,4:7,5:8}
og={0:0,2:6,4:4,5:3,7:1}
def dP(payload,alphabet_mode,ha,container_mode):
 alphabet=oe if alphabet_mode=="hex"else oh;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=lS[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kb=len(chars);lk=(-kb)%8
 if ha=="none"or container_mode=="padding_excluded":
  ns=0
 else:
  ns=lk
 rf=("".join(chars)+"="*ns).encode()
 return rf,kb,ns
def aQ(rf,alphabet_mode):
 alphabet=oe if alphabet_mode=="hex"else oh
 try:
  text=rf.decode("ascii").upper()
 except Exception:
  return None
 qu=text.rstrip("=");ns=len(text)-len(qu)
 if"="in qu:
  return None
 rem=len(qu)%8
 if rem not in og:
  return None
 if ns and(len(text)%8 or ns!=og[rem]):
  return None
 if any(c not in alphabet for c in qu):
  return None
 padded=qu+"="*((-len(qu))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def hX(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,ns=dP(payload,alphabet_mode,
  ha,container_mode)
 if label_mode=="lower_encoded":
  rf=rf.lower()
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"encoded_data_chars":8*kb,
  "padding_chars":8*ns,"encoded_line_crlfs":8*len(eol)*nq,
  "footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=aQ(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"base32",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,len(rf),len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("padding_count",ns),(
  "text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"base32_text":text,"base32_data":payload,"base32_encoded":
  rf}
_B16="0123456789ABCDEF";jn="0123456789abcdef"
def dO(payload,alphabet_mode,ha,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rf="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rf=" ".join(pairs)
 elif alphabet_mode=="colon":
  rf=":".join(pairs)
 elif alphabet_mode=="0x":
  rf="".join("0x"+p for p in pairs)
 else:
  rf="".join(pairs)
 raw=rf.encode()
 return raw,len(raw),0
def aP(rf,alphabet_mode):
 try:
  text=rf.decode("ascii")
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
 alphabet=jn if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def hW(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,ns=dO(payload,alphabet_mode,
  ha,container_mode)
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"encoded_data_chars":8*kb,
  "padding_chars":8*ns,"encoded_line_crlfs":8*len(eol)*nq,
  "footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=aP(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"base16",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,len(rf),len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("padding_count",ns),(
  "text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"base16_text":text,"base16_data":payload,"base16_encoded":
  rf}
def dV(payload,alphabet_mode):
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
def dU(payload,alphabet_mode,ha,container_mode):
 groups=dV(payload,alphabet_mode)
 if alphabet_mode=="space":
  rf=b" ".join(groups)
 else:
  rf=b"".join(groups)
 return rf,len(rf),0
def aV(rf,alphabet_mode):
 try:
  text=rf.decode("ascii")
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
   if dV(raw,"primary")[0].decode()!=group:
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
def h4(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  iK="<~";iD="~>"
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,ns=dU(payload,alphabet_mode,
  ha,container_mode)
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"encoded_data_chars":8*kb,
  "padding_chars":8*ns,"encoded_line_crlfs":8*len(eol)*nq,
  "footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=aV(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"base85",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,len(rf),len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("padding_count",ns),(
  "text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"base85_text":text,"base85_data":payload,"base85_encoded":
  rf}
oi=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
hz=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
hA=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cm(alphabet_mode):
 if alphabet_mode=="flickr":
  return hz
 if alphabet_mode=="ripple":
  return hA
 return oi
def dR(payload,alphabet_mode,ha,container_mode):
 alpha=cm(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jd="".join(reversed(digits));rf=alpha[0]*zeros+jd
 if alphabet_mode=="space":
  groups=[rf[i:i+8]for i in range(0,len(rf),8)];rf=" ".join(groups)
 raw=rf.encode()
 return raw,len(raw)-zeros,zeros
def aS(rf,alphabet_mode):
 try:
  text=rf.decode("ascii")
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
 alpha=cm(alphabet_mode)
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
def hZ(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,ns=dR(payload,alphabet_mode,
  ha,container_mode)
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"encoded_data_chars":8*kb,
  "padding_chars":8*ns,"encoded_line_crlfs":8*len(eol)*nq,
  "footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=aS(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"base58",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,len(rf),len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("padding_count",ns),(
  "text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"base58_text":text,"base58_data":payload,"base58_encoded":
  rf}
fN=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
jq=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
jp=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cn(alphabet_mode):
 if alphabet_mode=="upper":
  return jq
 if alphabet_mode=="lower":
  return jp
 return fN
def dS(payload,alphabet_mode,ha,container_mode):
 alpha=cn(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jd="".join(reversed(digits));rf=alpha[0]*zeros+jd
 if alphabet_mode=="space":
  groups=[rf[i:i+8]for i in range(0,len(rf),8)];rf=" ".join(groups)
 raw=rf.encode()
 return raw,len(raw)-zeros,zeros
def aT(rf,alphabet_mode):
 try:
  text=rf.decode("ascii")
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
 alpha=cn(alphabet_mode)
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
def h0(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,ns=dS(payload,alphabet_mode,
  ha,container_mode)
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"encoded_data_chars":8*kb,
  "padding_chars":8*ns,"encoded_line_crlfs":8*len(eol)*nq,
  "footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=aT(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"base62",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,len(rf),len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("padding_count",ns),(
  "text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"base62_text":text,"base62_data":payload,"base62_encoded":
  rf}
jo=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def dQ(payload,alphabet_mode,ha,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jo[d]for d in digits);i+=2
 kC=len(chars);hm=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jo[d]for d in digits);hm=2
 rf="".join(chars)
 if alphabet_mode=="space":
  groups=[rf[j:j+8]for j in range(0,len(rf),8)];rf=" ".join(groups)
  if groups:
   kC+=len(groups)-1
 raw=rf.encode()
 return raw,kC,hm
def aR(rf,alphabet_mode):
 try:
  text=rf.decode("ascii")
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
 if any(c not in jo for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jo.index(c)for c in text];raw=bytearray()
 pg=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pg,3):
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
def hY(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,ns=dQ(payload,alphabet_mode,
  ha,container_mode)
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"full_pair_chars":8*kb,
  "final_single_byte_chars":8*ns,"encoded_line_crlfs":8*len(eol)*
  nq,"footer":0 if pR else 8*len(iD),"footer_crlf":
  0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=aR(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"base45",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,rf.count(b" "),len(iC),len
  (iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("final_single_byte_chars",
  ns),("space_chars",rf.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"base45_text":text,"space_chars":rf.count(b" "),
  "base45_data":payload,"base45_encoded":rf}
jv=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def hQ(payload,alphabet_mode,ha,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 ns=(-len(data))%4;padded=data+bytes(ns);chars=[]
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
  chars.extend(jv[d]for d in digits)
 rf="".join(chars)
 if alphabet_mode=="space":
  groups=[rf[j:j+8]for j in range(0,len(rf),8)];rf=" ".join(groups)
 raw=rf.encode()
 return raw,len(raw),ns
def bu(rf,alphabet_mode):
 try:
  text=rf.decode("ascii")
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
 if any(c not in jv for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[jv.index(c)for c in text];raw=bytearray()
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
def qJ(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,ns=hQ(payload,alphabet_mode,
  ha,container_mode)
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"encoded_chars":8*kb,
  "encoded_line_crlfs":8*len(eol)*nq,"footer":0 if pR else 8
  *len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=bu(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)<kl:
   ok=False
  if any(hc[kl:]):
   ok=False
  hc=hc[:kl]
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"z85",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,rf.count(b" "),len(iC),len
  (iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("zero_pad_bytes",ns),
  ("space_chars",rf.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"z85_text":text,"space_chars":rf.count(b" "),
  "z85_data":payload,"z85_encoded":rf}
eG=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def eJ(mode):
 if mode=="rev_alpha":
  return eG[::-1]
 return eG
def bB(data,mode):
 alpha=eJ(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def dW(payload,alphabet_mode,ha,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rf,stats=bB(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rf[j:j+8]for j in range(0,len(rf),8)];rf=" ".join(groups)
 raw=rf.encode()
 return raw,len(raw),stats
def aW(rf,alphabet_mode):
 try:
  text=rf.decode("ascii")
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
 alpha=eJ(alphabet_mode)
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
 back=bytes(raw);again,_stats=bB(back,alphabet_mode)
 if again!=text:
  return None
 return back
def h5(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats=dW(payload,alphabet_mode,
  ha,container_mode)
 (qW,qX,pair_count,final_n,final_b,ns)=stats
 if line_size:
  lines=[rf[i:i+line_size]for i in range(0,len(rf),line_size)]
 else:
  lines=[rf]if rf else[]
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=b"".join(line+eol for line in lines)
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"encoded_chars":8*kb,
  "encoded_line_crlfs":8*len(eol)*nq,"footer":0 if pR else 8
  *len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  if not eol:
   gN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nq:
    ok=False
   gN=b"".join(rows)
  if gN!=rf:
   ok=False
  hc=aW(gN,alphabet_mode)
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"base91",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),len(rf),ns,byte_pad,
  len(text),kb,nq,rf.count(b" "),len(iC),len
  (iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",len(rf)),("final_flush_chars",
  ns),("space_chars",rf.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",qW),("chunk14_count",qX),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,len(rf),ns,kb)
  ,"trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"base91_text":text,"space_chars":rf.count(b" "),
  "base91_data":payload,"base91_encoded":rf}
def hM(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=hM(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def lY(data,i,cur,limit,mode):
 b=data[i];ln=hM(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def d8(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=lY(data,i,len(cur),limit,mode)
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
def jK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d8(data,alphabet_mode,line_size,eol)
def c6(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(m0):
   return None
  oT=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    q1=row[:-1]
   else:
    q1=row
   if q1[-1:]in(b" ",b"\t"):
    return None
   oT.append(q1)
 else:
  oT=[];pos=0
  for j,ln in enumerate(m0):
   q1=body[pos:pos+ln]
   if len(q1)!=ln:
    return None
   pos+=ln
   if j<len(m0)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if q1[-1:]in(b" ",b"\t"):
    return None
   oT.append(q1)
  if pos!=len(body):
   return None
 if[len(c)for c in oT]!=m0:
  return None
 text=b"".join(oT)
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
 back=bytes(out);again,_c,_s,_l=d8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rX(seq,line_size=76,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=jK(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"literal_chars":8*m4,"escaped_triplets"
  :24*mG,"literal_space_tab":8*iQ,"escaped_space_tab":24*
  it,"soft_breaks":8*ns,"soft_break_crlfs":8*len(eol)*
  ns,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pR
  else 8*len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=c6(gN,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"qp",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("soft_breaks",ns),(
  "literal_space_tab",iQ),("text_bytes",len(text)),(
  "literal_count",m4),("escaped_count",mG),(
  "escaped_space_tab",it),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"qp_text":text,"space_chars":iQ,"qp_data":payload,
  "qp_encoded":rf}
jt=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
om=set(b"!$&'()*+,;=")
def f1(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jt:
  return True
 if mode=="subdelims"and byte in om:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def jJ(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if f1(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def c5(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=jJ(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 ns=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],ns,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c5(data,alphabet_mode,line_size,eol)
def cw(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(m0):
   return None
  oT=rows
 else:
  oT=[];pos=0
  for ln in m0:
   q1=body[pos:pos+ln]
   if len(q1)!=ln:
    return None
   pos+=ln;oT.append(q1)
  if pos!=len(body):
   return None
 if[len(c)for c in oT]!=m0:
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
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
  elif f1(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=c5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p4(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=hL(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"literal_chars":8*m4,"percent_triplets"
  :24*mG,"line_crlfs":8*len(eol)*ns,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if pR else 8*len(iD),
  "footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=cw(gN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1)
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"pct",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "space_count",iQ),("text_bytes",len(text)),("literal_count",
  m4),("escaped_count",mG),("plus_count",it),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"pct_text":text,"space_chars":iQ,"pct_data":
  payload,"pct_encoded":rf}
def f4(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def f3(data,mode):
 offset=f4(mode)
 return"".join(chr(offset+byte)for byte in data)
def d7(data,mode):
 mapped=f3(data,mode)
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
def cx(data,mode,line_size,eol):
 raw=d7(data,mode);mapped=f3(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);pT=len(mapped)-basic
 rq=raw.count(b"-");gP=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,pT,rq,gP,ns,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def f2(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cx(data,alphabet_mode,line_size,eol)
def bV(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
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
 offset=f4(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cx(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nz(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=f2(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"punycode_body_chars":8*(kb-
  iQ),"delimiter_hyphens":8*iQ,"line_crlfs":8*len(eol)*
  ns,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pR
  else 8*len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=bV(gN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"puny",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "delimiter_hyphens",iQ),("text_bytes",len(text)),(
  "basic_count",m4),("nonbasic_count",mG),(
  "first_hyphen_pos",it),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"puny_text":text,"hyphen_chars":iQ,"puny_data":
  payload,"puny_encoded":rf}
def gf(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def ge(data,mode):
 offset=gf(mode)
 return"".join(chr(offset+byte)for byte in data)
qO=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gb(ch,mode):
 if mode=="optional":
  return ch in qO
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gd(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in qO:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in qO and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def ed(data,mode):
 mapped=ge(data,mode)
 if mode=="optional":
  return gd(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def jO(raw,mode):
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
def cE(data,mode,line_size,eol):
 raw=ed(data,mode);mapped=ge(data,mode)
 direct=sum(1 for ch in mapped if gb(ch,mode));se=len(mapped)-direct
 starts,terms=jO(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,se,len(starts),starts[0]if starts else-1,ns,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gc(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cE(data,alphabet_mode,line_size,eol)
def b2(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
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
 offset=gf(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n0(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=gc(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"utf7_body_chars":8*(kb-iQ-
  lD),"shift_starts":8*iQ,"shift_terminators":8*
  lD,"line_crlfs":8*len(eol)*ns,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pR else 8*len(iD),
  "footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=b2(gN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"utf7",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "shift_starts",iQ),("text_bytes",len(text)),("direct_count",
  m4),("shifted_count",mG),("first_shift_pos",it),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",lD),("shift_start_positions",nO),(
  "shift_terminator_positions",qz))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"utf7_text":text,"shift_chars":iQ,"utf7_data":
  payload,"utf7_encoded":rf}
def ga(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def f9(byte,mode):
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
def ec(data,mode):
 return"".join(f9(byte,mode)for byte in data).encode("ascii")
def jN(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;mQ=0;i=0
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
    mQ+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 l6=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-l6-u_count-mQ
 return(l6,u_count,esc,first,mQ,tuple(dist),other)
def cD(data,mode,line_size,eol):
 raw=ec(data,mode)
 (l6,u_count,esc,first,mQ,dist,other)=jN(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(l6,u_count,esc,first,ns,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mQ,
  dist,other)
 return body,encoded_chars,stats,lines
def f8(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cD(data,alphabet_mode,line_size,eol)
def b1(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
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
 back=bytes(out);again,_c,_s,_l=cD(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nY(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=f8(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"backslash_chars":8*m4,"u_chars":8*
  mG,"hex_digit_chars":8*lD,"other_body_chars":8*qz,
  "line_crlfs":8*len(eol)*ns,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=b1(gN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"uesc",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("backslash_count"
  ,m4),("u_count",mG),("first_escape_pos",it),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lD),("hex_digit_distribution",nO),(
  "other_body_chars",qz))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"uesc_text":text,"escape_chars":iQ,"uesc_data":
  payload,"uesc_encoded":rf}
def fV(byte,mode):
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
def d4(data,mode):
 return"".join(fV(byte,mode)for byte in data).encode("ascii")
def eP(mode):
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
def jC(raw,mode):
 dist=[0]*16;ent=0;first= -1;mQ=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=eP(mode);i=0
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
     mQ+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-mQ-semi
 return(amp,hash_count,ent,first,mQ,tuple(dist),other,x_count,semi
  )
def cu(data,mode,line_size,eol):
 raw=d4(data,mode)
 (amp,hash_count,ent,first,mQ,dist,other,x_count,semi)=jC(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,ns,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mQ,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def fU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cu(data,alphabet_mode,line_size,eol)
def bT(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eP(mode)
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
 back=bytes(out);again,_c,_s,_l=cu(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mP(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=fU(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,x_count,
  lw)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"ampersand_chars":8*m4,"hash_chars":8*
  mG,"x_chars":8*x_count,"hex_digit_chars":8*lD,
  "semicolon_chars":8*lw,"other_body_chars":8*qz,
  "line_crlfs":8*len(eol)*ns,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=bT(gN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"hent",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "entity_count",iQ),("text_bytes",len(text)),("ampersand_count"
  ,m4),("hash_count",mG),("first_entity_pos",it),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lD),("hex_digit_distribution",nO),(
  "other_body_chars",qz),("x_count",x_count),("semicolon_count",
  lw),("body_chars",kb))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"hent_text":text,"entity_chars":iQ,"hent_data":
  payload,"hent_encoded":rf}
def hG(byte,mode):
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
def eK(data,mode):
 return"".join(hG(byte,mode)for byte in data).encode("ascii")
def fT(mode):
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
def lU(raw,mode):
 dist=[0]*16;ent=0;first= -1;mQ=0;l6=0;rw=0;space=0
 pat=fT(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);l6+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));rw+=lead
   for c in digits:
    mQ+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-l6-mQ-space
 return(l6,rw,ent,first,mQ,tuple(dist),other,space,
  mQ-rw)
def cT(data,mode,line_size,eol):
 raw=eK(data,mode)
 (l6,rw,ent,first,mQ,dist,other,space,qf)=lU(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(l6,rw,ent,first,ns,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mQ,
  dist,other,space,qf)
 return body,encoded_chars,stats,lines
def hF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cT(data,alphabet_mode,line_size,eol)
def cq(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fT(mode)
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
 back=bytes(out);again,_c,_s,_l=cT(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oX(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=hF(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,x_count,
  lw)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"backslash_chars":8*m4,
  "leading_zero_hex_digit_chars":8*mG,"other_hex_digit_chars":8*
  lw,"space_chars":8*x_count,"other_body_chars":8*qz,
  "line_crlfs":8*len(eol)*ns,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=cq(gN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"css",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("backslash_count"
  ,m4),("leading_zero_hex_digit_count",mG),(
  "first_escape_pos",it),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lD),(
  "hex_digit_distribution",nO),("other_body_chars",qz),(
  "space_count",x_count),("other_hex_digit_count",lw),(
  "body_chars",kb))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"css_text":text,"escape_chars":iQ,"css_data":
  payload,"css_encoded":rf}
def jG(byte,mode):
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
def fY(data,mode):
 return"".join(jG(byte,mode)for byte in data).encode("ascii")
def hJ(mode):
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
def oA(raw,mode):
 dist=[0]*16;ent=0;first= -1;mQ=0;l6=0;u_count=0;brace=0;mI=0
 pat=hJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);l6+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mI+=1
   for c in digits:
    mQ+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-l6-u_count-brace-mQ
 return(l6,u_count,ent,first,mQ,tuple(dist),other,brace,
  mI)
def d5(data,mode,line_size,eol):
 raw=fY(data,mode)
 (l6,u_count,ent,first,mQ,dist,other,brace,mI)=oA(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(l6,u_count,ent,first,ns,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mQ,
  dist,other,brace,mI)
 return body,encoded_chars,stats,lines
def jF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d5(data,alphabet_mode,line_size,eol)
def cZ(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hJ(mode)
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
 back=bytes(out);again,_c,_s,_l=d5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ru(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=jF(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,x_count,
  lw)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"backslash_chars":8*m4,"u_chars":8*
  mG,"brace_chars":8*x_count,"hex_digit_chars":8*lD,
  "other_body_chars":8*qz,"line_crlfs":8*len(eol)*ns,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pR else 8*
  len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=cZ(gN,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"js",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("backslash_count"
  ,m4),("u_count",mG),("first_escape_pos",it),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lD),("hex_digit_distribution",nO),(
  "other_body_chars",qz),("brace_count",x_count),(
  "first_hex_digit_one_count",lw),("body_chars",kb))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"js_text":text,"escape_chars":iQ,"js_data":payload
  ,"js_encoded":rf}
def eW(byte,mode):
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
def dc(data,mode):
 return"".join(eW(byte,mode)for byte in data).encode("ascii")
def ea(mode):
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
def hN(raw,mode):
 dist=[0]*16;ent=0;first= -1;mQ=0;l6=0;x_count=0;brace=0;mI=0
 pat=ea(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);l6+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    mI+=1
   for c in digits:
    mQ+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-l6-x_count-brace-mQ
 return(l6,x_count,ent,first,mQ,tuple(dist),other,brace,
  mI)
def bX(data,mode,line_size,eol):
 raw=dc(data,mode)
 (l6,x_count,ent,first,mQ,dist,other,brace,mI)=hN(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(l6,x_count,ent,first,ns,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mQ,
  dist,other,brace,mI)
 return body,encoded_chars,stats,lines
def eV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bX(data,alphabet_mode,line_size,eol)
def bK(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ea(mode)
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
 back=bytes(out);again,_c,_s,_l=bX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lt(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=eV(payload,alphabet_mode,
  line_size,eol)
 (m4,mG,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,x_count,
  lw)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"backslash_chars":8*m4,"x_chars":8*
  mG,"brace_chars":8*x_count,"hex_digit_chars":8*lD,
  "other_body_chars":8*qz,"line_crlfs":8*len(eol)*ns,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pR else 8*
  len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=bK(gN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"regex",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("backslash_count"
  ,m4),("x_count",mG),("first_escape_pos",it),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",lD),("hex_digit_distribution",nO),(
  "other_body_chars",qz),("brace_count",x_count),(
  "first_hex_digit_one_count",lw),("body_chars",kb))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"regex_text":text,"escape_chars":iQ,"regex_data":
  payload,"regex_encoded":rf}
dK={}
def qM(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def fM(packed_bytes,n,coder="lzma2",no="identifiers",bcj
 =False,iv=False,files=1,folders=None,fg=None,
 gQ=None):
 if folders is None:
  folders=1;fg=[packed_bytes];gQ=[n]
 pack=(1+qM(0)+qM(folders)+1+sum(qM(x)for x in
  fg)+1+1+4*folders+1)
 if coder=="lzma1":
  gB=1+3+qM(5)+5
 elif coder=="copy":
  gB=1+1
 else:
  gB=1+1+qM(1)+1
 if bcj:
  gB+=1+4
 unpack=(1+1+qM(folders)+1+folders*(qM(2 if bcj else 1)+
  gB)+1+sum(qM(x)for x in gQ)+(qM(n)if bcj
  else 0)+1+1+4*folders+1)
 if no=="none":
  name_prop=0;name_bytes=0
 elif no=="x":
  name_bytes=4;name_prop=1+qM(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+qM(1+24*files)+1+24*files
 kt=(1+qM(files)+name_prop+(32 if iv else 0)+1)
 total=1+1+pack+unpack+1+kt+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":kt,
  "name_bytes":name_bytes,"name_prop":name_prop}
def ja(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jh=False,qc=4,coder="lzma2",
 container_mode="primary",no="identifiers",solid=None,bcj=False,
 iv=False):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 wlit=max(1,mc(v))if v else 0
 mz=chunk_size if coder=="lzma2"else max(1,n)
 j3=[seq[i:i+mz]for i in range(0,n,mz)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;cN=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;du=0;g9=0
 packed_bits=0;ka=0;decoded=[];ok=True;fg=[]
 for ci,chunk in enumerate(j3):
  base=ci*mz;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;iI=0;counts["uncompressed_chunk"]+=1
   ka+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ka))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;g9+=pad;packed_bits+=payload+pad
   fg.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,iI,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=jI(chunk,i,window,max_len,overlap,jh)
   gL=ell<min_match
   if lazy and not gL and i+1<m:
    o7,_dn=jI(chunk,i+1,window,max_len,overlap,jh)
    if o7>=ell+1:
     gL=True
   if gL:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qc>0 else[];tokens=[];lE=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    pv=mc(ell)
    if qc>0 and arg in ring:
     slot=ring.index(arg);charge=4+pv;tkind="rep_match"
    else:
     slot= -1;charge=20+pv;tkind="explicit_match"
    if qc>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qc:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   lE+=charge
  if coder=="lzma1":
   choice="lzma";iI=0;payload=lE+32;pad=(-payload)%8;sb=0
   reset="lzma1"
  else:
   g1=lE+32;pH=(-g1)%8;eE=m*wlit
   lH=(-eE)%8
   if 48+g1+pH<=24+eE+lH:
    choice="lzma"
   else:
    choice="uncompressed"
   sb=(24+eE+lH-(48+g1+pH))
   if choice=="lzma":
    iI=48;payload=g1;pad=pH;reset="dict+state+props"
   else:
    iI=24;payload=eE;pad=lH;reset="uncompressed"
    sb= -sb
  chunk_headers+=iI;g9+=pad;packed_bits+=iI+payload+pad
  fg.append((iI+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   iI,payload,pad,sb))
  if choice=="lzma":
   cN+=lE;du+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    ka+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ka))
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
   uncomp_bits+=payload;ka+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ka))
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
 if solid=="nonsolid"and len(j3)>1:
  end_control=8*len(j3)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=fM(packed_bytes,n,coder=coder,no=no,bcj=
   bcj,iv=iv,files=files,folders=len(j3)or 1,
   fg=fg or[0],gQ=[len(c)for c in
   j3]or[0])
 else:
  meta=fM(packed_bytes,n,coder=coder,no=no,bcj=
   bcj,iv=iv,files=files)
 signature=256;fq=8*meta["bytes"]
 if container_mode=="encoded_header":
  rn=meta["bytes"];fj=24+8*rn+8
  enc=fM(fj//8,rn);mC=1+enc["pack"]+enc["unpack"]+1
  fq=8*mC+fj
  meta=dict(meta,bytes=mC,encoded_header_packed=fj)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fq=0
 elif container_mode=="no_container":
  signature=0;fq=0
 fF=cN+uncomp_bits
 split={"signature":signature,"metadata":fq,"chunk_headers":
  chunk_headers,"tokens":fF,"end_marker":du,
  "padding":g9,"end_control":end_control}
 total=sum(split.values());payload=fF+du;header=total-payload
 fixed=total-fF
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(j3),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
dK={}
def eY(byte,mode):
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
def dd(data,mode):
 return"".join(eY(byte,mode)for byte in data).encode("ascii")
def eb(mode):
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
def hO(raw,mode):
 dist=[0]*16;ent=0;first= -1;mQ=0;dollar=0;quote=0;l6=0;u_count=0
 zero=0;one=0;pat=eb(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);l6+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    mQ+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-l6-u_count-zero-one-mQ
 return(dollar,quote,l6,u_count,zero,one,ent,first,mQ,tuple
  (dist),other)
def bY(data,mode,line_size,eol):
 raw=dd(data,mode)
 (dollar,quote,l6,u_count,zero,one,ent,first,mQ,dist,other)\
  =hO(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,l6,u_count,zero,one,ent,first,ns,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,mQ,dist,other)
 return body,encoded_chars,stats,lines
def eX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bY(data,alphabet_mode,line_size,eol)
def bL(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eb(mode)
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
 back=bytes(out);again,_c,_s,_l=bY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ly(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=eX(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,m4,u_count,zero_count,one_count,
  iQ,it,ns,jA,max_line_len,mean_line_len
  ,lD,nO,qz)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*m4,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  lD,"other_body_chars":8*qz,"line_crlfs":8*len(eol)*
  ns,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pR
  else 8*len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=bL(gN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"shell",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",m4)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",it),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lD),(
  "hex_digit_distribution",nO),("other_body_chars",qz),(
  "body_chars",kb))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"shell_text":text,"escape_chars":iQ,"shell_data":
  payload,"shell_encoded":rf}
fP=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def eT(byte,mode):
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
def c4(data,mode):
 return"".join(eT(byte,mode)for byte in data).encode("ascii")
def d6(mode):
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
def hK(raw,mode):
 li=mode in fP;dist=[0]*(8 if li else 16);ent=0;first= -1
 dollar=0;quote=0;l6=0;u_count=0;x_count=0;iV=0;mQ=0
 pat=d6(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);l6+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if li:
    iV+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mQ+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-l6-u_count-x_count-iV-mQ
 return(dollar,quote,l6,u_count,x_count,iV,ent,first,
  mQ,tuple(dist),other)
def bU(data,mode,line_size,eol):
 raw=c4(data,mode)
 (dollar,quote,l6,u_count,x_count,iV,ent,first,mQ,
  dist,other)=hK(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eT(byte,mode).encode("ascii")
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
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,l6,u_count,x_count,iV,ent,first,
  ns,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,mQ,dist,other)
 return body,encoded_chars,stats,lines
def eS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bU(data,alphabet_mode,line_size,eol)
def bF(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d6(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in fP:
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
 back=bytes(out);again,_c,_s,_l=bU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lg(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=eS(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,m4,u_count,x_count,octal_digit_count,
  iQ,it,ns,jA,max_line_len,mean_line_len
  ,lD,nO,qz)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*m4,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lD,"other_body_chars":8*qz,"line_crlfs":8*len(eol)*
  ns,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pR
  else 8*len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=bF(gN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"octal",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",m4)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",it),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lD),("digit_distribution",nO),("other_body_chars",
  qz),("body_chars",kb))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"octal_text":text,"escape_chars":iQ,"octal_data":
  payload,"octal_encoded":rf}
cl=("octalesc",)
def hI(byte,mode):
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
def eQ(data,mode):
 return"".join(hI(byte,mode)for byte in data).encode("ascii")
def fW(mode):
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
def lW(raw,mode):
 li=mode in cl;dist=[0]*(8 if li else 16);ent=0
 first= -1;dollar=0;quote=0;l6=0;u_count=0;x_count=0;iV=0;mQ=0
 pat=fW(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);l6+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if li:
    iV+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mQ+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-l6-u_count-x_count-iV-mQ
 return(dollar,quote,l6,u_count,x_count,iV,ent,first,
  mQ,tuple(dist),other)
def cX(data,mode,line_size,eol):
 raw=eQ(data,mode)
 (dollar,quote,l6,u_count,x_count,iV,ent,first,mQ,
  dist,other)=lW(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=hI(byte,mode).encode("ascii")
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
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,l6,u_count,x_count,iV,ent,first,
  ns,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,mQ,dist,other)
 return body,encoded_chars,stats,lines
def hH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cX(data,alphabet_mode,line_size,eol)
def cv(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fW(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cl:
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
 back=bytes(out);again,_c,_s,_l=cX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pl(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=hH(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,m4,u_count,x_count,octal_digit_count,
  iQ,it,ns,jA,max_line_len,mean_line_len
  ,lD,nO,qz)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*m4,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  lD,"other_body_chars":8*qz,"line_crlfs":8*len(eol)*
  ns,"final_crlf":8*len(eol)if lines else 0,"footer":0 if pR
  else 8*len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=cv(gN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"hex",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",m4)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",it),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lD),("digit_distribution",nO),("other_body_chars",
  qz),("body_chars",kb))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"hex_text":text,"escape_chars":iQ,"hex_data":
  payload,"hex_encoded":rf}
eH=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bj=("octalesc",)
def dZ(byte,mode):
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
def co(data,mode):
 return"".join(dZ(byte,mode)for byte in data).encode("ascii")
def cR(mode):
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
def dX(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def fR(raw,mode):
 h9=mode in eH;li=mode in bj
 if h9:
  dist=[0]*2
 elif li:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;l6=0;zero_count=0;x_count=0
 iV=0;mQ=0;gu=0;pat=cR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dX(m,mode);b_count+=token.count(98)
   l6+=token.count(92);x_count+=token.count(120)
   if h9:
    gu+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif li:
    iV+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mQ+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-l6-zero_count-x_count-iV\
  -mQ
 return(b_count,one_count,l6,zero_count,x_count,iV,ent,
  first,mQ,tuple(dist),other,gu)
def bC(data,mode,line_size,eol):
 raw=co(data,mode)
 (b_count,one_count,l6,zero_count,x_count,iV,ent,first,
  mQ,dist,other,gu)=fR(raw,mode)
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
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,l6,zero_count,x_count,iV,ent,
  first,ns,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,mQ,dist,other,gu)
 return body,encoded_chars,stats,lines
def dY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bC(data,alphabet_mode,line_size,eol)
def bk(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cR(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dX(m,mode)
   if mode in eH:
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
def h8(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=dY(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,m4,zero_count,x_count,octal_digit_count,
  iQ,it,ns,jA,max_line_len,mean_line_len
  ,lD,nO,qz,binary_digit_count)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*m4,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*lD,"other_body_chars":8*qz,
  "line_crlfs":8*len(eol)*ns,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if pR else 8*len(iD),"footer_crlf":0 if
  pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=bk(gN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"binary",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",m4),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",it),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",lD),(
  "digit_distribution",nO),("other_body_chars",qz),(
  "body_chars",kb),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"binary_text":text,"escape_chars":iQ,"binary_data"
  :payload,"binary_encoded":rf}
dG=("primary","boundary","check","minimal","chrprint")
a4=("primary","boundary","check","minimal","chrprint",
 "dent")
aZ=("binesc",);a5=("octalesc",)
def cW(byte,mode):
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
def bR(data,mode):
 return"".join(cW(byte,mode)for byte in data).encode("ascii"
  )
def cr(mode):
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
def cU(m,mode):
 return m.group(1)
def eL(raw,mode):
 gH=mode in a4;h9=mode in aZ
 li=mode in a5
 if gH:
  dist=[0]*10
 elif h9:
  dist=[0]*2
 elif li:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;l6=0;binary_digit_count=0
 x_count=0;iV=0;mQ=0;pat=cr(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cU(m,mode);d_count+=token.count(100)
   l6+=token.count(92);x_count+=token.count(120)
   if gH:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif h9:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif li:
    iV+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mQ+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-l6-binary_digit_count-x_count\
  -iV-mQ
 total_digit_count=decimal_digit_count+binary_digit_count+iV+mQ
 return(d_count,decimal_digit_count,l6,binary_digit_count,x_count,
  iV,ent,first,mQ,tuple(dist),other,total_digit_count)
def bl(data,mode,line_size,eol):
 raw=bR(data,mode)
 (d_count,decimal_digit_count,l6,binary_digit_count,x_count,
  iV,ent,first,mQ,dist,other,total_digit_count)=eL(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cW(byte,mode).encode("ascii")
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
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,l6,binary_digit_count,x_count,
  iV,ent,first,ns,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,mQ,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def cV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bl(data,alphabet_mode,line_size,eol)
def ba(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cr(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cU(m,mode)
   if mode in dG:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aZ:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a5:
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
 back=bytes(out);again,_c,_s,_l=bl(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def gG(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=cV(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,m4,binary_digit_count,x_count,
  octal_digit_count,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,
  total_digit_count)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*m4,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lD,"other_body_chars":8*
  qz,"line_crlfs":8*len(eol)*ns,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pR else 8*len(iD),
  "footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=ba(gN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"decimal",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  m4),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  it),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lD),("digit_distribution",
  nO),("other_body_chars",qz),("body_chars",kb),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"decimal_text":text,"escape_chars":iQ,
  "decimal_data":payload,"decimal_encoded":rf}
dN=("primary","boundary","check","minimal","chrprint")
a8=("primary","boundary","check","minimal","chrprint")
aO=("descesc","dent");a1=("binesc",)
a9=("octalesc",)
def de(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cB(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dg(byte,mode):
 if mode=="minimal":
  return"\\t"+cB(byte)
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
  return"\\t"+de(byte)
 return"\\t"+de(byte)
def bZ(data,mode):
 return"".join(dg(byte,mode)for byte in data).encode("ascii"
  )
def cC(mode):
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
def bM(m,mode):
 return m.group(1)
def e0(raw,mode):
 ht=mode in a8
 gH=mode in aO
 h9=mode in a1;li=mode in a9
 if ht:
  dist=[0]*3
 elif gH:
  dist=[0]*10
 elif h9:
  dist=[0]*2
 elif li:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;l6=0;decimal_digit_count=0
 x_count=0;iV=0;mQ=0;pat=cC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bM(m,mode)
   t_count+=token.count(116);l6+=token.count(92);x_count+=token.count(120)
   if ht:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gH:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif h9:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif li:
    iV+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mQ+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-l6-decimal_digit_count\
  -x_count-iV-mQ
 total_digit_count=ternary_digit_count+decimal_digit_count+iV+mQ
 return(t_count,ternary_digit_count,l6,decimal_digit_count,x_count
  ,iV,ent,first,mQ,tuple(dist),other,total_digit_count)
def bq(data,mode,line_size,eol):
 raw=bZ(data,mode)
 (t_count,ternary_digit_count,l6,decimal_digit_count,x_count,
  iV,ent,first,mQ,dist,other,total_digit_count)=e0(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dg(byte,mode).encode("ascii")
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
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,l6,decimal_digit_count,x_count
  ,iV,ent,first,ns,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,mQ,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def df(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bq(data,alphabet_mode,line_size,eol)
def be(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cC(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bM(m,mode)
   if mode in dN:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a1:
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
 back=bytes(out);again,_c,_s,_l=bq(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hs(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=df(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,m4,decimal_digit_count,x_count,
  octal_digit_count,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,
  total_digit_count)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*m4,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*lD,"other_body_chars":8*
  qz,"line_crlfs":8*len(eol)*ns,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if pR else 8*len(iD),
  "footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=be(gN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"ternary",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  m4),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  it),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lD),("digit_distribution",
  nO),("other_body_chars",qz),("body_chars",kb),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"ternary_text":text,"escape_chars":iQ,
  "ternary_data":payload,"ternary_encoded":rf}
bQ=("primary","boundary","check","minimal","chrprint")
aH=("primary","boundary","check","minimal",
 "chrprint")
ay=("ternesc",);ax=("descesc","dent")
aD=("binesc",);aI=("octalesc",)
def bG(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bn(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def at(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bI(byte,mode):
 if mode=="minimal":
  return"\\q"+bn(byte)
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
  return"\\q"+bG(byte)
 return"\\q"+bG(byte)
def bb(data,mode):
 return"".join(bI(byte,mode)for byte in data).encode(
  "ascii")
def bo(mode):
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
def a2(m,mode):
 return m.group(1)
def cy(raw,mode):
 dA=mode in aH
 ht=mode in ay
 gH=mode in ax
 h9=mode in aD
 li=mode in aI
 if dA:
  dist=[0]*4
 elif ht:
  dist=[0]*3
 elif gH:
  dist=[0]*10
 elif h9:
  dist=[0]*2
 elif li:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;l6=0;ternary_digit_count=0
 x_count=0;iV=0;mQ=0;pat=bo(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a2(m,mode)
   q_count+=token.count(113);l6+=token.count(92);x_count+=token.count(120)
   if dA:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ht:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif gH:
    for c in digits:
     dist[c-48]+=1
   elif h9:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif li:
    iV+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mQ+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-l6-ternary_digit_count\
  -x_count-iV-mQ
 total_digit_count=quaternary_digit_count+ternary_digit_count+iV\
  +mQ
 return(q_count,quaternary_digit_count,l6,ternary_digit_count,
  x_count,iV,ent,first,mQ,tuple(dist),other,
  total_digit_count)
def aX(data,mode,line_size,eol):
 raw=bb(data,mode)
 (q_count,quaternary_digit_count,l6,ternary_digit_count,x_count,
  iV,ent,first,mQ,dist,other,total_digit_count)=cy(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bI(byte,mode).encode("ascii")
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
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,l6,ternary_digit_count,
  x_count,iV,ent,first,ns,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mQ,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aX(data,alphabet_mode,line_size,eol)
def aJ(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bo(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a2(m,mode)
   if mode in bQ:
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
   elif mode in aI:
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
def dz(seq,line_size=64,alphabet_mode="primary",ha
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=bH(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,m4,ternary_digit_count,x_count,
  octal_digit_count,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,
  total_digit_count)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*m4,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lD,
  "other_body_chars":8*qz,"line_crlfs":8*len(eol)*ns,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pR else 8*
  len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=aJ(gN,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"quaternary",data_mode,n,8*len(iJ),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  m4),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  it),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",lD),("digit_distribution",
  nO),("other_body_chars",qz),("body_chars",kb),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"quaternary_text":text,"escape_chars":iQ,
  "quaternary_data":payload,"quaternary_encoded":rf}
dL=("primary","boundary","check","minimal","chrprint")
a6=("primary","boundary","check","minimal","chrprint")
az=("quatesc",);aN=("ternesc",)
aM=("descesc","dent");a0=("binesc",)
a7=("octalesc",)
def c7(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cz(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def au(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aK(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def c9(byte,mode):
 if mode=="minimal":
  return"\\5"+cz(byte)
 if mode=="quatesc":
  return"\\q"+au(byte)
 if mode=="ternesc":
  return"\\t"+aK(byte)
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
  return"\\5"+c7(byte)
 return"\\5"+c7(byte)
def bW(data,mode):
 return"".join(c9(byte,mode)for byte in data).encode("ascii"
  )
def cA(mode):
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
def bJ(m,mode):
 return m.group(1)
def eU(raw,mode):
 hg=mode in a6
 dA=mode in az
 ht=mode in aN
 gH=mode in aM
 h9=mode in a0;li=mode in a7
 if hg:
  dist=[0]*5
 elif dA:
  dist=[0]*4
 elif ht:
  dist=[0]*3
 elif gH:
  dist=[0]*10
 elif h9:
  dist=[0]*2
 elif li:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;l6=0
 quaternary_digit_count=0;x_count=0;iV=0;mQ=0
 pat=cA(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bJ(m,mode)
   if hg:
    five_count+=token.count(53)
   l6+=token.count(92);x_count+=token.count(120)
   if hg:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif dA:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ht:
    for c in digits:
     dist[c-48]+=1
   elif gH:
    for c in digits:
     dist[c-48]+=1
   elif h9:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif li:
    iV+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mQ+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-l6-quaternary_digit_count\
  -x_count-iV-mQ
 total_digit_count=senary_digit_count+quaternary_digit_count+iV+mQ
 return(five_count,senary_digit_count,l6,quaternary_digit_count,
  x_count,iV,ent,first,mQ,tuple(dist),other,
  total_digit_count)
def bp(data,mode,line_size,eol):
 raw=bW(data,mode)
 (five_count,senary_digit_count,l6,quaternary_digit_count,x_count,
  iV,ent,first,mQ,dist,other,total_digit_count)=eU(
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
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,l6,quaternary_digit_count,
  x_count,iV,ent,first,ns,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mQ,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def c8(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bp(data,alphabet_mode,line_size,eol)
def bc(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cA(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bJ(m,mode)
   if mode in dL:
    value=int(digits,5)
   elif mode in az:
    value=int(digits,4)
   elif mode in aN:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a0:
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
 back=bytes(out);again,_c,_s,_l=bp(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hf(seq,line_size=64,alphabet_mode="primary",ha=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=c8(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,m4,quaternary_digit_count,x_count,
  octal_digit_count,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,
  total_digit_count)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*m4,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lD,
  "other_body_chars":8*qz,"line_crlfs":8*len(eol)*ns,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pR else 8*
  len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=bc(gN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"quinary",data_mode,n,8*len(iJ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",m4),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",it),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lD),("digit_distribution",nO),("other_body_chars",
  qz),("body_chars",kb),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"quinary_text":text,"escape_chars":iQ,
  "quinary_data":payload,"quinary_encoded":rf}
bA=("primary","boundary","check","minimal","chrprint")
aE=("primary","boundary","check","minimal",
 "chrprint")
ai=("triesc",);ag=("duoesc",)
am=("unesc",);aB=("nonesc",)
al=("octesc",);ah=("septesc",)
aC=("senesc",);aq=("quinesc",)
ab=("quatesc",);ar=("ternesc",)
ap=("descesc","dent");aA=("binesc",)
aF=("octalesc",)
def br(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def bf(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def af(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def ak(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def av(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aj(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aw(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def an(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def ao(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bt(byte,mode):
 if mode=="minimal":
  return"\\q"+bf(byte)
 if mode=="triesc":
  return"\\t"+af(byte)
 if mode=="duoesc":
  return"\\d"+ac(byte)
 if mode=="unesc":
  return"\\u"+ak(byte)
 if mode=="nonesc":
  return"\\9"+av(byte)
 if mode=="octesc":
  return"\\8"+aj(byte)
 if mode=="septesc":
  return"\\7"+ae(byte)
 if mode=="senesc":
  return"\\6"+aw(byte)
 if mode=="quinesc":
  return"\\5"+an(byte)
 if mode=="quatesc":
  return"\\q"+aa(byte)
 if mode=="ternesc":
  return"\\t"+ao(byte)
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
  return"\\q"+br(byte)
 return"\\q"+br(byte)
def a3(data,mode):
 return"".join(bt(byte,mode)for byte in data).encode(
  "ascii")
def bg(mode):
 if mode=="minimal":
  return re.compile(rb"\\q(0|[1-9ABCD][0-9ABCD]{0,2})")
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
 return re.compile(rb"\\q([0-9ABCD]{3})")
def aY(m,mode):
 return m.group(1)
def b0(raw,mode):
 cM=mode in aE
 eB=mode in ai
 en=mode in ag
 fI=mode in am
 iU=mode in aB
 ft=mode in al
 ey=mode in ah
 i7=mode in aC
 hg=mode in aq
 dA=mode in ab
 ht=mode in ar
 gH=mode in ap
 h9=mode in aA
 li=mode in aF
 if cM:
  dist=[0]*14
 elif eB:
  dist=[0]*13
 elif en:
  dist=[0]*12
 elif fI:
  dist=[0]*11
 elif iU:
  dist=[0]*9
 elif ft:
  dist=[0]*8
 elif ey:
  dist=[0]*7
 elif i7:
  dist=[0]*6
 elif hg:
  dist=[0]*5
 elif dA:
  dist=[0]*4
 elif ht:
  dist=[0]*3
 elif gH:
  dist=[0]*10
 elif h9:
  dist=[0]*2
 elif li:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;tetradecary_digit_count=0;l6=0
 tridecary_digit_count=0;x_count=0;iV=0;mQ=0
 pat=bg(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=aY(m,mode)
   if cM:
    q_count+=token.count(113)
   l6+=token.count(92);x_count+=token.count(120)
   if cM:
    tetradecary_digit_count+=len(digits)
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif eB:
    tridecary_digit_count+=len(digits)
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif en:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif fI:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif iU:
    for c in digits:
     dist[c-48]+=1
   elif ft:
    for c in digits:
     dist[c-48]+=1
   elif ey:
    for c in digits:
     dist[c-48]+=1
   elif i7:
    for c in digits:
     dist[c-48]+=1
   elif hg:
    for c in digits:
     dist[c-48]+=1
   elif dA:
    for c in digits:
     dist[c-48]+=1
   elif ht:
    for c in digits:
     dist[c-48]+=1
   elif gH:
    for c in digits:
     dist[c-48]+=1
   elif h9:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif li:
    iV+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    mQ+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-tetradecary_digit_count-l6-tridecary_digit_count\
  -x_count-iV-mQ
 total_digit_count=tetradecary_digit_count+tridecary_digit_count+iV\
  +mQ
 return(q_count,tetradecary_digit_count,l6,tridecary_digit_count,
  x_count,iV,ent,first,mQ,tuple(dist),other,
  total_digit_count)
def aL(data,mode,line_size,eol):
 raw=a3(data,mode)
 (q_count,tetradecary_digit_count,l6,tridecary_digit_count,x_count
  ,iV,ent,first,mQ,dist,other,total_digit_count)=b0(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bt(byte,mode).encode("ascii")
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
 ns=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,tetradecary_digit_count,l6,tridecary_digit_count,
  x_count,iV,ent,first,ns,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,mQ,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bs(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aL(data,alphabet_mode,line_size,eol)
def aG(body,mode,line_size,eol,m0):
 if not body:
  return b""if not m0 else None
 oT=[];pos=0
 for idx,ln in enumerate(m0):
  q1=body[pos:pos+ln]
  if len(q1)!=ln:
   return None
  pos+=ln;oT.append(q1)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in oT:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(oT)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bg(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=aY(m,mode)
   if mode in bA:
    value=int(digits,14)
   elif mode in ai:
    value=int(digits,13)
   elif mode in ag:
    value=int(digits,12)
   elif mode in am:
    value=int(digits,11)
   elif mode in aB:
    value=int(digits,9)
   elif mode in al:
    value=int(digits,8)
   elif mode in ah:
    value=int(digits,7)
   elif mode in aC:
    value=int(digits,6)
   elif mode in aq:
    value=int(digits,5)
   elif mode in ab:
    value=int(digits,4)
   elif mode in ar:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aA:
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
 back=bytes(out);again,_c,_s,_l=aL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def cL(seq,line_size=64,alphabet_mode="primary",
 ha="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=f6(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mc(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  nR=(data_bits+7)//8;data_bytes=dict_bytes+nR
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(nR*8-data_bits)).to_bytes(nR,"big")if nR else b""
  else:
   sym=bytes(nR)
  payload=dictionary+sym;byte_pad=nR*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  iK=(f"-----begin {member_name}-----")
  iD=(f"-----end {member_name}-----")
 else:
  iK=(f"-----BEGIN {member_name}-----")
  iD=(f"-----END {member_name}-----")
 iJ=iK.encode()+eol;iC=iD.encode()+eol
 rf,kb,stats,lines=bs(payload,alphabet_mode
  ,line_size,eol)
 (q_count,tetradecary_digit_count,m4,tridecary_digit_count,x_count
  ,octal_digit_count,iQ,it,ns,jA,
  max_line_len,mean_line_len,lD,nO,qz,
  total_digit_count)=stats
 nq=len(lines)
 pR=container_mode in("no_header_footer","header_footer_excluded")
 kA=b""if pR else iJ
 kB=b""if pR else iC;body=rf+(eol if lines else b"")
 text=kA+body+kB
 split={"header":0 if pR else 8*len(iK),"header_crlf":0 if
  pR else 8*len(eol),"q_chars":8*q_count,"tetradecary_digit_chars":
  8*tetradecary_digit_count,"backslash_chars":8*m4,
  "tridecary_digit_chars":8*tridecary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*lD,
  "other_body_chars":8*qz,"line_crlfs":8*len(eol)*ns,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if pR else 8*
  len(iD),"footer_crlf":0 if pR else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hd=data_bits;iI=total-hd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not pR:
   if not raw.startswith(iJ):
    ok=False
   raw=raw[len(iJ):]
   if not raw.endswith(iC):
    ok=False
   raw=raw[:len(raw)-len(iC)]if iC else raw
  gN=raw
  if gN!=body:
   ok=False
  hc=aG(gN,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hc is None:
   ok=False;hc=b""
  kl=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hc)!=kl:
   ok=False
  if alphabet_mode=="check":
   if len(hc)<4:
    ok=False;hc=b""
   else:
    body,chk=(hc[:-4],hc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hc=body
  if hc!=payload:
   ok=False
  if len(hc)!=data_bytes:
   ok=False
  fork=hc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");eA=len(sym)*8;decoded=[]
    for t in range(n):
     shift=eA-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ka=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ka+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ka))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+iI/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+iI\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 nw=((0,n,"tetradecary",data_mode,n,8*len(iJ),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(iK,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nq,len(iJ),kb,ns,byte_pad,len
  (text),kb,nq,iQ,len(iC),len(
  iC),len(text),line_size,data_mode,len(iJ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(iK.encode()),tuple(iD.
  encode()),tuple(b"-----END"))
 fields=(("header",len(iJ)),("data_bytes",data_bytes),("lines",
  nq),("encoded_chars",kb),("line_breaks",ns),(
  "escape_count",iQ),("text_bytes",len(text)),("q_count",q_count
  ),("tetradecary_digit_count",tetradecary_digit_count),(
  "backslash_count",m4),("tridecary_digit_count",
  tridecary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",it),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  lD),("digit_distribution",nO),("other_body_chars",
  qz),("body_chars",kb),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":iI,"preamble":iI,
  "payload":hd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  nw,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ns,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":iI,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ns,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ns,"archive_pad_bytes":ns,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,kb,ns,kb),
  "trailer_hex":(tuple(iC),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(iJ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(iJ),"main_block":len
  (iJ),"file_block":len(iJ),"archive_block_bytes":len(
  iJ)+len(iC),"dir_offset":len(iJ),
  "dir_length":nq,"offsets":(len(iJ),),"header_bytes":
  iJ,"tetradecary_text":text,"escape_chars":iQ,
  "tetradecary_data":payload,"tetradecary_encoded":rf}
def bz(ids):
 key=tuple(ids)
 if key in dK:
  return dK[key]
 result=ad(list(ids));dK[key]=result
 return result
def ad(ids):
 freq=iE(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=cJ(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cL(ids)
 dC=float(cL(ids,alphabet_mode="triesc")[
  "total"])
 dp=float(cL(ids,alphabet_mode="duoesc")[
  "total"])
 eF=float(cL(ids,alphabet_mode="unesc")["total"
  ])
 g6=float(cL(ids,alphabet_mode="nonesc")["total"]
  )
 es=float(cL(ids,alphabet_mode="octesc")[
  "total"])
 dB=float(cL(ids,alphabet_mode="septesc")[
  "total"])
 hj=float(cL(ids,alphabet_mode="senesc")["total"]
  )
 fw=float(hf(ids)["total"])
 cK=float(dz(ids)["total"])
 fE=float(hs(ids)["total"])
 e5=float(gG(ids)["total"])
 gv=float(h8(ids)["total"])
 mR=float(pl(ids)["total"]);iW=float(lg(ids)["total"])
 jc=float(ly(ids)["total"])
 i0=float(lt(ids)["total"]);pq=float(ru(ids)["total"])
 mo=float(oX(ids)["total"]);kJ=float(mP(ids)["total"])
 lG=float(nY(ids)["total"]);lK=float(n0(ids)["total"])
 lq=float(nz(ids)["total"]);nu=float(p4(ids)["total"])
 p8=float(rX(ids)["total"]);gr=float(h5(ids)["total"])
 n6=float(qJ(ids)["total"])
 gm=float(hY(ids)["total"])
 go=float(h0(ids)["total"])
 gn=float(hZ(ids)["total"])
 gq=float(h4(ids)["total"])
 gk=float(hW(ids)["total"])
 gl=float(hX(ids)["total"])
 gp=float(h3(ids)["total"])
 lO=float(n5(ids)["total"]);n4=float(qH(ids)["total"])
 n1=float(qE(ids)["total"]);mT=float(pn(ids)["total"])
 mS=float(pm(ids)["total"]);mN=float(pj(ids)["total"])
 n2=float(qF(ids)["total"]);nt=float(p3(ids)["total"])
 ob=float(qL(ids)["total"]);l4=float(oI(ids)["total"])
 mZ=float(px(ids)["total"]);l5=float(oJ(ids)["total"])
 mb=float(oP(ids)["total"]);nD=float(p9(ids)["total"])
 oH=float(qT(ids)["total"]);j9=float(mn(ids)["total"])
 nU=float(qy(ids)["total"])
 hk=float(ja(ids)["total"])
 n9=float(qK(ids)["total"]);lP=float(oa(ids)["total"])
 kD=float(mO(ids)["total"]);qI=float(sx(ids)["total"])
 ig=float(jW(ids)["total"]);nh=float(pK(ids)["total"])
 ee=float(e1(ids,0.5)[0])if n else 0.0
 iS=float(kY(ids)["total"])
 kZ=float(nf(ids)["total"]);kW=float(nc(ids)["total"])
 na=float(pG(ids)["total"]);kX=float(nd(ids)["total"])
 ne=float(pI(ids)["total"])
 hn=float(jf(ids)["total"])
 m9=float(pD(ids)["total"]);lQ=float(oc(ids)["total"])
 gx=float(ie(ids)["total"])
 e6=float(gI(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rb=ke(ids)
 pm_c=rS(ids);gol=iG(ids);rans_c=nC(ids);tans_c=nT(ids)
 mY,_,_=gT(freq)
 kK=float(sum(f*mY[x]for x,f in freq.items()))
 fB=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 rv=n*h_bits;_,pF=rz(ids);bwt=oO(ids);ppm=p6(ids)
 ctw=oY(ids);rep=ew(ids);dmc=o4(ids)
 k0=float(ng(ids)["total"])
 g8=[("tetradecary",b_lz),("tridecary",dC),(
  "duodecary",dp),("undecary",eF),("nonary",
  g6),("octonary",es),("septenary",dB)
  ,("senary",hj),("quinary",fw),("quaternary",
  cK),("ternary",fE),("decimal",e5),(
  "binary",gv),("hex",mR),("octal",iW),("shell"
  ,jc),("regex",i0),("js",pq),("css",mo),(
  "hent",kJ),("uesc",lG),("utf7",lK),("puny",
  lq),("pct",nu),("qp",p8),("base91",gr),(
  "z85",n6),("base45",gm),("base62",go),(
  "base58",gn),("base85",gq),("base16",gk),
  ("base32",gl),("base64",gp),("yenc",lO),(
  "xxe",n4),("uue",n1),("hqx",mT),("hog",mS),
  ("grp",mN),("wad",n2),("pak",nt),("zoo",ob)
  ,("arc",l4),("lha",mZ),("arj",l5),("cab",mb
  ),("rar",nD),("ar",oH),("cpio",j9),("tar",
  nU),("7z",hk),("zip",n9),("zlib",lP),(
  "gzip",kD),("xz",qI),("bzip2",ig),("lzx",
  nh),("lznt1",iS),("lzrw",kZ),("lzjb",kW
  ),("lzf",na),("lzma",kX),("lzo",ne),("snappy",
  hn),("lz4",m9),("zstd",lQ),("brotli",
  gx),("deflate",e6),("lzss",k0),("lzw",
  float(pJ(ids)["total"])),("lz77",k0),("adaptive_huffman",
  float(e2(ids))),("elias_delta",float(rb["totals"][
  "delta"])),("elias_gamma",float(rb["totals"]["gamma"])),(
  "elias_omega",float(rb["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",kK),
  ("shannon_length",fB),("fixed_length",float(n*mc(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",rv),(
  "arithmetic_terminated",rv+2 if n else 0.0),("adaptive_arithmetic"
  ,ee),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",pF)]
 ij=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  g8)
 elems=core["elements"];counts=core["counts"];m6=counts.get("literal",0)
 rep_n=0;km=0;si=m6;g0=core["archive_blocks"]
 eD=core["extra_n"];qY=core["chunks"]
 def nQ(vals):
  return(r12(rH(vals)),r12(nm(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(rT(vals)))
 def ms(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def j4(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];pz=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 rx=sorted(pz,key=lambda r:(-r[1],repr(r[0])))[:10]
 kS=sorted(pz,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mc(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 lA=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "q_chars",split["q_chars"]),("tetradecary_digit_chars",split[
  "tetradecary_digit_chars"]),("backslash_chars",split["backslash_chars"]
  ),("tridecary_digit_chars",split["tridecary_digit_chars"]),("x_chars",
  split["x_chars"]),("octal_digit_chars",split["octal_digit_chars"]),(
  "hex_digit_chars",split["hex_digit_chars"]),("other_body_chars",split[
  "other_body_chars"]),("line_crlfs",split["line_crlfs"]),("final_crlf",
  split["final_crlf"]),("footer",split["footer"]),("footer_crlf",split[
  "footer_crlf"]),))
 sb=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];ih=[e[6]for e in elems]
 fv=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-rv),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),si,m6,rep_n,km,qY,
  g0,eD,n,r12(ratio(si,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+km,si)),nQ(ml_vals),nQ(of_vals)
  ,nQ(ih),ms(ml_vals),ms(of_vals),ms
  (core["rep_slots"]),ms([e[2]for e in elems]),lA,(core[
  "wlit"],core["chunk_size"],core["window"]),(qY,g0,
  eD),(si,qY,n),tuple(rx),tuple(kS),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sb,j4((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),j4((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",qY,qY),("header_block",g0,qY),(
  "extra_block",eD,qY),("token",si,si),(
  "literal",m6,si),("rep_match",rep_n,si),(
  "explicit_match",km,si),("match",rep_n+km,si)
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
 ji=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 iY,prev=[],None
 for k in ks:
  pc=cL(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   q7=(0.0,)*6
  else:
   q7=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  iY.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+q7);prev=vals
 cj=(fv,ij,ji,tuple(
  iY))
 primary=per_token
 def jj(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cL(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def jX(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 hu=[jj("line_76",line_size=76),jj("line_72",
  line_size=72),jj("no_wrapping",line_size=0),jj(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jj
  ("minimal_tetradecary",alphabet_mode="minimal"),jj(
  "tridecary_escape",alphabet_mode="triesc"),jj(
  "duodecary_escape",alphabet_mode="duoesc"),jj(
  "undecary_escape",alphabet_mode="unesc"),jj("nonary_escape",
  alphabet_mode="nonesc"),jj("octonary_escape",alphabet_mode=
  "octesc"),jj("septenary_escape",alphabet_mode="septesc"),
  jj("senary_escape",alphabet_mode="senesc"),jj(
  "quinary_escape",alphabet_mode="quinesc"),jj(
  "quaternary_escape",alphabet_mode="quatesc"),jj(
  "ternary_escape",alphabet_mode="ternesc"),jj("decimal_escape",
  alphabet_mode="descesc"),jj("decimal_entity",alphabet_mode=
  "dent"),jj("binary_escape",alphabet_mode="binesc"),jj
  ("hex_escape",alphabet_mode="hexesc"),jj("octal_escape",
  alphabet_mode="octalesc"),jj("shell_escape",alphabet_mode=
  "shellesc"),jj("regex_escape",alphabet_mode="regexesc"),
  jj("js_escape",alphabet_mode="jsesc"),jj("css_escape"
  ,alphabet_mode="cssesc"),jj("html_entity",alphabet_mode="hent"
  ),jj("chr_printable",alphabet_mode="chrprint"),jj(
  "checksum_double_sha256",alphabet_mode="check"),jj("lf",
  line_mode="lf"),jj("longer_label",label_mode="longer"),
  jj("no_header_footer",container_mode="no_header_footer"),
  jj("header_footer_excluded",container_mode=
  "header_footer_excluded"),jj("crlfs_excluded",container_mode=
  "crlfs_excluded"),jj("container_excluded",container_mode=
  "data_only"),jj("data_8bit",data_mode="byte8"),jj(
  "data_utf8_newline",data_mode="utf8"),jj("data_dictionary",
  data_mode="dictionary"),jj("reversed",list(reversed(ids))),
  jj("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jj("hapax_removed",[x for x in ids if x not in hapax]),
  jj("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  hu.append(jj(f"cap_{cap_k}_overflow",jX(
   cap_k)))
 half=n//2
 rO=[jj("first_half",ids[:half]),jj("second_half",
  ids[half:]),jj("even_positions",ids[1::2]),jj(
  "odd_positions",ids[0::2])]
 if hapax:
  mw=f6(hapax)[0];o5=[x for x in ids if x!=mw]
 else:
  o5=list(ids)
 q9=[]
 for x in ids:
  q9.append(x)
  if x in hapax:
   q9.append(x)
 i8=[jj("drop_one_hapax_type",o5),jj(
  "duplicate_hapax",q9)]
 variants=(tuple(hu),tuple(rO),tuple(i8))
 sgt=sd(freq)if n else{"h":0.0,"p0":0.0}
 qp=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=lv(freq)[0];katz_h=gU(freq)[0];jm_h=kh(jm_qs(freqs))
 kn_h,mkn_h,_=kP(freq);wb_h,n3,_=lM(freq)
 rh,qh,sd_b=dk(ids);huff_l=ratio(kK,n)
 nL=ratio(fB,n);rk=float(mc(v))if v>1 else 0.0
 hR=(e1(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(pF,n)
 lz_c=len(kV(ids)["phrases"]);rB=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 rU=ratio(sum(ppm["escape_counts"].values()),n)
 rh=[("tetradecary",ratio(b_lz,n)*ln2),("tridecary",ratio(
  dC,n)*ln2),("duodecary",ratio(dp,n)*ln2),(
  "undecary",ratio(eF,n)*ln2),("nonary",ratio(g6,n)
  *ln2),("octonary",ratio(es,n)*ln2),("septenary",ratio(
  dB,n)*ln2),("senary",ratio(hj,n)*ln2),("quinary"
  ,ratio(fw,n)*ln2),("quaternary",ratio(cK,n)*
  ln2),("ternary",ratio(fE,n)*ln2),("decimal",ratio(
  e5,n)*ln2),("binary",ratio(gv,n)*ln2),("hex",ratio
  (mR,n)*ln2),("octal",ratio(iW,n)*ln2),("shell",ratio(
  jc,n)*ln2),("regex",ratio(i0,n)*ln2),("js",ratio(
  pq,n)*ln2),("css",ratio(mo,n)*ln2),("hent",ratio(
  kJ,n)*ln2),("uesc",ratio(lG,n)*ln2),("utf7",ratio(
  lK,n)*ln2),("puny",ratio(lq,n)*ln2),("pct",ratio(
  nu,n)*ln2),("qp",ratio(p8,n)*ln2),("base91",ratio(
  gr,n)*ln2),("z85",ratio(n6,n)*ln2),("base45",ratio(
  gm,n)*ln2),("base62",ratio(go,n)*ln2),("base58",
  ratio(gn,n)*ln2),("base85",ratio(gq,n)*ln2),(
  "base16",ratio(gk,n)*ln2),("base32",ratio(gl,n)*ln2
  ),("base64",ratio(gp,n)*ln2),("yenc",ratio(lO,n)*ln2)
  ,("xxe",ratio(n4,n)*ln2),("uue",ratio(n1,n)*ln2),("hqx",
  ratio(mT,n)*ln2),("hog",ratio(mS,n)*ln2),("grp",ratio(
  mN,n)*ln2),("wad",ratio(n2,n)*ln2),("pak",ratio(nt
  ,n)*ln2),("zoo",ratio(ob,n)*ln2),("arc",ratio(l4,n)*ln2),
  ("lha",ratio(mZ,n)*ln2),("arj",ratio(l5,n)*ln2),("cab",
  ratio(mb,n)*ln2),("rar",ratio(nD,n)*ln2),("ar",ratio(
  oH,n)*ln2),("cpio",ratio(j9,n)*ln2),("tar",ratio(
  nU,n)*ln2),("7z",ratio(hk,n)*ln2),("zip",ratio(
  n9,n)*ln2),("zlib",ratio(lP,n)*ln2),("gzip",ratio(
  kD,n)*ln2),("xz",ratio(qI,n)*ln2),("bzip2",ratio(
  ig,n)*ln2),("lzx",ratio(nh,n)*ln2),("lznt1",ratio(
  iS,n)*ln2),("lzrw",ratio(kZ,n)*ln2),("lzjb",ratio(
  kW,n)*ln2),("lzf",ratio(na,n)*ln2),("lzma",ratio(
  kX,n)*ln2),("lzo",ratio(ne,n)*ln2),("snappy",ratio(
  hn,n)*ln2),("lz4",ratio(m9,n)*ln2),("zstd",ratio(
  lQ,n)*ln2),("brotli",ratio(gx,n)*ln2),("deflate",
  ratio(e6,n)*ln2),("lzss",ratio(k0,n)*ln2),("lzw",
  ratio(pJ(ids)["total"],n)*ln2),("lz77",ratio(k0,n)*ln2),(
  "adaptive_huffman",ratio(e2(ids),n)*ln2),("elias_delta",
  ratio(rb["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rb[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rb["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",rU),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",rB),(
  "huffman",huff_l*ln2),("shannon_length",nL*ln2),("fixed_length",
  rk*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(rv+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  hR*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qp),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  n3),("perks",gJ(freqs,ratio(1,v))[0]),("laplace",
  gJ(freqs,1.0)[0]),("jeffreys",gJ(freqs,0.5)[0]),(
  "wolpert_wolf",gJ(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",rM(freqs)["primary"])]+rh
 lr={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sc=sd_b/ln2;entropy_comp=[]
 for label,val in rh:
  val_b=val if label in lr else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sc)),r12(ratio(val_b-per_token,sc))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qh]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];oZ=mp=q4=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);oZ+=ratio(count,v)
  mp+=ratio(k*count,n)
  mL=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);q4+=mL
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  pE=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=pE
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   oZ),r12(mp),r12(mL),r12(q4),r12(pE),r12
   (cum_lz),r12(rH([occ_lengths[i]for i in idx])),r12(rH([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  q4+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(rH([occ_lengths[i
  ]for i in gt_idx])),r12(rH([first_pos[x]for x in gt]))))
 mm=(h_bits,per_token)
 gK=f6(x for x,f in freq.items()if f>=3);per_id=[]
 rZ,rY={},{}
 for ident in gK:
  f=freq[ident];p=ratio(f,n);nJ= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;rP=list(ids);rP.remove(ident)
  qC=[x for x in ids if x!=ident]
  def leave(seq):
   qn=iE(seq)
   hb=(cJ(qn)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cL(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mm):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,pW=leave(rP);typ,qB=leave(qC)
  rZ[ident]=qB[1]-mm[1];rY[ident]=pW[1]-mm[1]
  jR=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(nJ),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(jR),r12(ratio(jR,b_lz)))+occ+typ)
 if gK:
  l7=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  qU=[f6(x for x in gK if test(rZ[x]))for
   test in l7]
  mB=sorted(gK,key=lambda x:(-freq[x],repr(x)))
  o6=sorted(gK,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(rZ[x]),r12(rY[x])
    )
  eligible=(len(gK),stats4([rZ[x]for x in gK]),
   stats4([rY[x]for x in gK]),[(len(bd),bd)for bd in
   qU],[entry(x)for x in mB[:10]],[entry(x)for x in o6[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nm(vals)),r12(rT(vals))]
  bands={"above_mean":f6(x for x,f in freq.items()if f*v>n),
   "at_mean":f6(x for x,f in freq.items()if f*v==n),
   "below_mean":f6(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"tetradecary":cj,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def lF(ids):
 freq=iE(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def mt():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def io():
 out=[]
 for text in mt():
  out+=re.findall(r"analyze_results identifier-tetradecary-escape",text,
   flags=re.IGNORECASE)
 return out
def do():
 return sum(len(re.findall(r"identifier-tetradecary-escape",t,flags=re.
  IGNORECASE))for t in mt())
def test_analyze_results_identifier_tetradecary_escape_total():
 ids=cf();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_tetradecary_escape_maximum():
 ids=cf()
 assert max(iE(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gj(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_tetradecary_escape_minimum():
 ids=cf()
 assert min(iE(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gj(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_tetradecary_escape_plugin():
 rW=bz(cf())
 assert rW["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_tetradecary_escape_primary():
 rW=bz(cf())
 assert rW["tetradecary"]==EXPECTED_TETRADECARY
 assert rW["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_TETRADECARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","q_chars",
  "tetradecary_digit_chars","backslash_chars","tridecary_digit_chars",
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
 assert sum(prim[42][22][17][1])==3*prim[42][23];assert len(prim[42][22][17][1])==14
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_TETRADECARY[1])==93
 assert EXPECTED_TETRADECARY[1][0][0]=="tetradecary"
 assert EXPECTED_TETRADECARY[1][1][0]=="tridecary"
 assert EXPECTED_TETRADECARY[1][2][0]=="duodecary"
 assert EXPECTED_TETRADECARY[1][3][0]=="undecary"
 assert EXPECTED_TETRADECARY[1][4][0]=="nonary"
 assert EXPECTED_TETRADECARY[1][5][0]=="octonary"
 assert EXPECTED_TETRADECARY[1][6][0]=="septenary"
 assert EXPECTED_TETRADECARY[1][7][0]=="senary"
 assert EXPECTED_TETRADECARY[1][8][0]=="quinary"
 assert EXPECTED_TETRADECARY[1][9][0]=="quaternary"
 assert EXPECTED_TETRADECARY[1][10][0]=="ternary"
 assert EXPECTED_TETRADECARY[1][11][0]=="decimal"
 assert EXPECTED_TETRADECARY[1][12][0]=="binary"
 assert EXPECTED_TETRADECARY[1][13][0]=="hex"
 assert EXPECTED_TETRADECARY[1][14][0]=="octal"
 assert EXPECTED_TETRADECARY[1][15][0]=="shell"
 assert EXPECTED_TETRADECARY[1][16][0]=="regex"
 assert EXPECTED_TETRADECARY[1][17][0]=="js"
 assert EXPECTED_TETRADECARY[1][18][0]=="css"
 assert EXPECTED_TETRADECARY[1][19][0]=="hent"
 assert EXPECTED_TETRADECARY[1][20][0]=="uesc"
 assert EXPECTED_TETRADECARY[1][21][0]=="utf7"
 assert EXPECTED_TETRADECARY[1][22][0]=="puny"
 assert EXPECTED_TETRADECARY[1][23][0]=="pct"
 assert EXPECTED_TETRADECARY[1][24][0]=="qp"
 assert EXPECTED_TETRADECARY[1][25][0]=="base91"
 assert EXPECTED_TETRADECARY[1][26][0]=="z85"
 assert EXPECTED_TETRADECARY[1][27][0]=="base45"
 assert EXPECTED_TETRADECARY[1][28][0]=="base62"
 assert EXPECTED_TETRADECARY[1][29][0]=="base58"
 assert EXPECTED_TETRADECARY[1][30][0]=="base85"
 assert EXPECTED_TETRADECARY[1][31][0]=="base16"
 assert EXPECTED_TETRADECARY[1][32][0]=="base32"
 assert EXPECTED_TETRADECARY[1][33][0]=="base64"
 assert EXPECTED_TETRADECARY[1][34][0]=="yenc"
 assert EXPECTED_TETRADECARY[1][35][0]=="xxe"
 assert EXPECTED_TETRADECARY[1][36][0]=="uue"
 assert EXPECTED_TETRADECARY[1][37][0]=="hqx"
 assert EXPECTED_TETRADECARY[1][38][0]=="hog"
 assert EXPECTED_TETRADECARY[1][39][0]=="grp"
 assert EXPECTED_TETRADECARY[1][40][0]=="wad"
 assert EXPECTED_TETRADECARY[1][41][0]=="pak"
 assert EXPECTED_TETRADECARY[1][42][0]=="zoo"
 assert EXPECTED_TETRADECARY[1][43][0]=="arc"
 assert EXPECTED_TETRADECARY[1][44][0]=="lha"
 assert EXPECTED_TETRADECARY[1][45][0]=="arj"
 assert EXPECTED_TETRADECARY[1][46][0]=="cab"
 assert EXPECTED_TETRADECARY[1][47][0]=="rar"
 assert EXPECTED_TETRADECARY[1][48][0]=="ar"
 assert EXPECTED_TETRADECARY[1][49][0]=="cpio"
 assert EXPECTED_TETRADECARY[1][50][0]=="tar"
 assert EXPECTED_TETRADECARY[1][51][0]=="7z"
 assert EXPECTED_TETRADECARY[1][52][0]=="zip"
 assert EXPECTED_TETRADECARY[1][53][0]=="zlib"
 assert EXPECTED_TETRADECARY[1][54][0]=="gzip";assert prim[42][22][7][0]=="q_count"
 assert prim[42][22][8][0]=="tetradecary_digit_count"
 assert prim[42][22][9][0]=="backslash_count"
 assert prim[42][22][10][0]=="tridecary_digit_count"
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
 assert EXPECTED_TETRADECARY[1][55][0]=="xz"
 for row in EXPECTED_TETRADECARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_TETRADECARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_tetradecary_escape_prefix():
 rows=EXPECTED_TETRADECARY[3];prim=EXPECTED_TETRADECARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_tetradecary_escape_variants():
 rW=bz(cf())
 assert rW["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==43
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_tetradecary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_tetradecary_escape_comp():
 rW=bz(cf())
 assert rW["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==126
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["tetradecary",
  "tridecary","duodecary","undecary","nonary","octonary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert rW["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert rW["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_tetradecary_escape_spectrum():
 rW=bz(cf())
 assert rW["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_tetradecary_escape_eligible():
 rW=bz(cf())
 assert rW["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_tetradecary_escape_elig_ids():
 oL=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);oL+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(oL)==EXPECTED_ELIGIBLE[0]
 assert len(set(oL))==len(oL);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(oL);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_tetradecary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 oN=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert oN==sorted(oN)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_tetradecary_escape_summary():
 rW=bz(cf())
 assert rW["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_tetradecary_escape_bands():
 rW=bz(cf())
 assert rW["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_tetradecary_escape_top_shares():
 ids=cf();assert lF(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_tetradecary_escape_top10():
 freq=iE(cf())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_tetradecary_escape_bottom10():
 freq=iE(cf())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_tetradecary_escape_dist():
 freq=iE(cf())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_tetradecary_escape_probes():
 gamma=0.5772156649015328606;assert abs(q8(1)+gamma)<1e-9
 assert abs(qA(1)-math.pi**2/6)<1e-9;assert ep(5)=="00101"
 assert el(5)=="01101";assert et(4)=="101000"
 assert bE(1)==[0];assert bE(2)==[1]
 assert bE(3)==[0,0];assert bE(4)==[1,0]
 assert dh(0)==8
 assert bs(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,
  0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bs(b"\x00","primary",64,b"\r\n")[0]==b"\\q000"
 assert bs(b"Hello","primary",64,b"\r\n")[0]==b"\\q052\\q073\\q07A"b"\\q07A\\q07D"
 assert bs(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bs(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\q0\\q1\\qA\\q143"
 assert bs(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aG(b"\\t000\\t168\r\n","triesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aG(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bs(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bs(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bs(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bs(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bs(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bs(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bs(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\q068\\q000"
 assert aG(b"\\q000\r\n","primary",64,b"\r\n",[5])\
  ==b"\x00"
 assert aG(b"\\q052\\q073\r\n","primary",64,b"\r\n"
  ,[10])==b"He"
 assert aG(b"\\q143\r\n","primary",64,b"\r\n",[5])\
  ==b"\xff"
 assert aG(b"\\q144\r\n","primary",64,b"\r\n",[5])is None
 assert aG(b"\\qDDD\r\n","primary",64,b"\r\n",[5])is None
 assert aG(b"\\q00a\r\n","primary",64,b"\r\n",[5])is None
 assert aG(b"\\q00b\r\n","primary",64,b"\r\n",[5])is None
 assert aG(b"\\q00c\r\n","primary",64,b"\r\n",[5])is None
 assert aG(b"\\q00d\r\n","primary",64,b"\r\n",[5])is None
 assert aG(b"\\q00E\r\n","primary",64,b"\r\n",[5])is None
 assert aG(b"\\x000\r\n","primary",64,b"\r\n",[5])is None
 assert aG(b"q000\r\n","primary",64,b"\r\n",[4])is None
 assert aG(b"\\q00\r\n","primary",64,b"\r\n",[4])is None
 assert aG(b"\\q0\\q1\\qA\\q143\r\n","minimal",64,
  b"\r\n",[14])==b"\x00\x01\x0a\xff"
 assert aG(b"\\q00\r\n","minimal",64,b"\r\n",[4])is None
 assert aG(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aG(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert aG(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aG(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aG(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aG(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aG(b"\\8000\\8377\r\n","octesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aG(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aG(b"\\7000\\7513\r\n","septesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aG(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aG(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aG(b"\\t100111\r\n","ternesc",64,b"\r\n",[8
  ])is None
 assert bs(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aG(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bs(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aG(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aG(b"Hi&<>$'\\q068\\q000\r\n","chrprint",64
  ,b"\r\n",[17])==b"Hi&<>$'\\\x00"
 assert aG(b"\\q000 \r\n","primary",64,b"\r\n",[6])is None
 assert aG(b"\\q000\t\r\n","primary",64,b"\r\n",[6]
  )is None
 assert aG(b"\xff\\q000\r\n","primary",64,b"\r\n",[
  6])is None
 md=bs(b"foob","check",64,b"\r\n")
 qa=aG(md[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in md[3]])
 assert qa[:4]==b"foob";assert len(qa)==8
 single=cL(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["tetradecary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["tetradecary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("q_count",single["data_bytes"])
 assert single["fields"][8]==("tetradecary_digit_count",3*single[
  "data_bytes"])
 assert single["fields"][9]==("backslash_count",single["data_bytes"])
 assert single["fields"][10]==("tridecary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",3*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cL(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cL(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 pB=cL([f"x{i}"for i in range(70)]);assert pB["chunks"]==1
 assert pB["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"triesc"},{"alphabet_mode":"duoesc"},{"alphabet_mode":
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
  assert cL(seq,**kw)["decode_ok"]is True,kw
 assert hf(seq)["decode_ok"]is True
 assert dz(seq)["decode_ok"]is True
 assert hs(seq)["decode_ok"]is True
 assert ly(seq)["decode_ok"]is True
 assert lt(seq)["decode_ok"]is True;assert ru(seq)["decode_ok"]is True
 assert oX(seq)["decode_ok"]is True;assert mP(seq)["decode_ok"]is True
 assert nz(seq)["decode_ok"]is True;assert p4(seq)["decode_ok"]is True
 assert h5(seq)["decode_ok"]is True;assert qJ(seq)["decode_ok"]is True
 assert hY(seq)["decode_ok"]is True
 assert hY(seq)["decode_ok"]is True
 assert h0(seq)["decode_ok"]is True;assert qF(seq)["decode_ok"]is True
 assert p3(seq)["decode_ok"]is True;assert oI(seq)["decode_ok"]is True
 assert oJ(seq)["decode_ok"]is True;assert oP(seq)["decode_ok"]is True
 assert p9(seq)["decode_ok"]is True;assert qT(seq)["decode_ok"]is True
 assert mn(seq)["decode_ok"]is True
 assert ja(seq)["decode_ok"]is True;assert qK(seq)["decode_ok"]is True
 assert oa(seq)["decode_ok"]is True;assert mO(seq)["decode_ok"]is True
 assert sx(seq)["decode_ok"]is True;assert jW(seq)["decode_ok"]is True
 assert pK(seq)["decode_ok"]is True;assert kY(seq)["decode_ok"]is True
 assert nc(seq)["decode_ok"]is True;assert pG(seq)["decode_ok"]is True
 assert nd(seq)["decode_ok"]is True;assert pI(seq)["decode_ok"]is True
 assert jf(seq)["decode_ok"]is True;assert pD(seq)["decode_ok"]is True
 assert oc(seq)["decode_ok"]is True
 assert ie(seq)["decode_ok"]is True
 assert gI(seq)["decode_ok"]is True
 assert ng(seq)["decode_ok"]is True;assert qS(seq)["decode_ok"]is True
 assert e2(seq)==qS(seq)["total"];empty=bz([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["tetradecary"][3]==()
 qd=bz(["a"]*20);assert qd["eligible"][0]==1
 assert qd["plugin"][0]==0.0;assert qd["primary"]>0.0
 nn=["a","b","a","c","a","b"];mixed=bz(nn)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert rS(seq)["decode_ok"]is True
 assert iG(seq)["decode_ok"]is True
 assert nT(seq)["decode_ok"]is True;assert nC(seq)["decode_ok"]is True
 assert ke(seq)["decode_ok"]is True;assert pJ(seq)["decode_ok"]is True
def test_analyze_results_identifier_tetradecary_escape_first_last():
 ids=cf();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert io()==EXPECTED_DOC_ANCHORS
 assert do()==EXPECTED_DOC_OCCURRENCES
